//! Network connectivity: the former-ligand adjacency graph and its connected components.
//!
//! In a glass or network system the formers (P, Si…) are linked into clusters through
//! bridging ligands (an O bonded to two or more formers). `cube_sdf` builds its
//! clusters from this graph.

use crate::neighbor::NeighborList;
use ferro_core::Result;
use ferro_core::{Frame, PeriodicCell};


/// 配体按所连形成子数量分类。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LigandKind {
    /// 不连任何形成子（free / 自由氧）
    Free,
    /// 仅连 1 个形成子（non-bridging / 非桥氧）
    NonBridging,
    /// 连 ≥2 个形成子（bridging / 桥氧）
    Bridging,
}

impl LigandKind {
    /// 按形成子邻居数分类。
    pub fn from_former_count(n: usize) -> Self {
        match n {
            0 => LigandKind::Free,
            1 => LigandKind::NonBridging,
            _ => LigandKind::Bridging,
        }
    }

    /// 输出排序权重：桥氧(0) < 非桥氧(1) < 自由氧(2)。
    pub fn sort_rank(&self) -> u8 {
        match self {
            LigandKind::Bridging => 0,
            LigandKind::NonBridging => 1,
            LigandKind::Free => 2,
        }
    }
}

/// 单 (former, ligand) 对的网络邻接图。所有 `*_local` 索引为该图内的
/// 局部下标；`former_global` / `ligand_global` 将其映射回 `frame.atoms` 全局下标。
#[derive(Debug, Clone)]
pub struct NetworkGraph {
    /// former 局部下标 → 全局原子下标
    pub former_global: Vec<usize>,
    /// ligand 局部下标 → 全局原子下标
    pub ligand_global: Vec<usize>,
    /// former_local → 截断内的 [ligand_local]
    pub f_l_adj: Vec<Vec<usize>>,
    /// 每个 ligand 的类型（Free/NonBridging/Bridging）
    pub ligand_kind: Vec<LigandKind>,
    /// 每个 former 的个人 Qn（所连桥联配体数）
    pub former_qn: Vec<u8>,
    /// 连通分量，每个元素为一组 former_local 下标（共享桥联配体即连通）
    pub components: Vec<Vec<usize>>,
}

/// Network graph of one (former, ligand) pair.
///
/// Two formers are in the same connected component when they share at least one
/// bridging ligand (one bonded to >= 2 formers). `cutoff` is the former–ligand bond
/// cutoff \[Å\]. With no former or no ligand the graph is empty (`components` empty).
/// `Err` when the frame has no 3-D periodic cell, the cell is singular (e.g. a slab
/// with `c = 0`), or `cutoff` exceeds its minimum-image bound.
pub fn build_network_graph(
    frame: &Frame,
    former: &str,
    ligand: &str,
    cutoff: f64,
) -> Result<NetworkGraph> {
    let cell = PeriodicCell::of(frame)?;
    let mut former_global: Vec<usize> = Vec::new();
    let mut ligand_global: Vec<usize> = Vec::new();
    for (i, atom) in frame.atoms().enumerate() {
        if atom.element == former {
            former_global.push(i);
        } else if atom.element == ligand {
            ligand_global.push(i);
        }
    }

    let nf = former_global.len();
    let nl = ligand_global.len();
    let mut f_l_adj: Vec<Vec<usize>> = vec![Vec::new(); nf];
    let mut l_f_adj: Vec<Vec<usize>> = vec![Vec::new(); nl];

    if nf == 0 || nl == 0 {
        return Ok(NetworkGraph {
            former_global,
            ligand_global,
            f_l_adj,
            ligand_kind: vec![LigandKind::Free; nl],
            former_qn: vec![0; nf],
            components: Vec::new(),
        });
    }

    // Neighbours come sorted by atom index, and ligand_global is ascending, so each
    // former's ligands are visited in the same order as a scan over all of them
    let nlist = NeighborList::build(frame.positions(), &cell, cutoff)?;
    let mut local_ligand: Vec<Option<usize>> = vec![None; frame.n_atoms()];
    for (li, &la) in ligand_global.iter().enumerate() {
        local_ligand[la] = Some(li);
    }
    for (fi, &fa) in former_global.iter().enumerate() {
        // The distance the neighbour list measured, tested as classify tests it (review R4-8,
        // reopened as 2026-11-22 D5-9: this copy still measured every pair again)
        for (la, d, _) in nlist.neighbors_of(fa) {
            let Some(li) = local_ligand[la] else { continue };
            if d < cutoff {
                f_l_adj[fi].push(li);
                l_f_adj[li].push(fi);
            }
        }
    }

    let ligand_kind: Vec<LigandKind> = l_f_adj
        .iter()
        .map(|fs| LigandKind::from_former_count(fs.len()))
        .collect();

    let former_qn: Vec<u8> = f_l_adj
        .iter()
        .map(|ls| {
            ls.iter()
                .filter(|&&li| ligand_kind[li] == LigandKind::Bridging)
                .count() as u8
        })
        .collect();

    // 边：每个桥联配体把其形成子邻居两两相连（链式即可触发并查集合并）
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for (li, kind) in ligand_kind.iter().enumerate() {
        if *kind == LigandKind::Bridging {
            let fs = &l_f_adj[li];
            for w in fs.windows(2) {
                edges.push((w[0], w[1]));
            }
        }
    }

    let (comp_id, n_comp) = connected_components(nf, &edges);
    let mut components: Vec<Vec<usize>> = vec![Vec::new(); n_comp];
    for (fi, &cid) in comp_id.iter().enumerate() {
        components[cid].push(fi);
    }

    Ok(NetworkGraph {
        former_global,
        ligand_global,
        f_l_adj,
        ligand_kind,
        former_qn,
        components,
    })
}

/// Connected components by union-find.
///
/// Returns `(component_id_per_node, n_components)`. Component ids follow the order in
/// which each component is first met walking the nodes `0..n`, so they do not depend
/// on which node ends up the root.
pub fn connected_components(n: usize, edges: &[(usize, usize)]) -> (Vec<usize>, usize) {
    let mut parent: Vec<usize> = (0..n).collect();
    let mut size = vec![1usize; n];
    for &(a, b) in edges {
        union(&mut parent, &mut size, a, b);
    }
    let mut root_to_id: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    let mut next_id = 0usize;
    let comp_id: Vec<usize> = (0..n)
        .map(|x| {
            let r = find(&mut parent, x);
            *root_to_id.entry(r).or_insert_with(|| {
                let i = next_id;
                next_id += 1;
                i
            })
        })
        .collect();
    (comp_id, next_id)
}

/// Iterative with path halving. The recursive form went O(n) deep on a chain (a long
/// phosphate chain links formers one after another) and overflowed a rayon thread's
/// stack, aborting the process.
fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// Union by size, so trees stay O(log n) deep.
fn union(parent: &mut [usize], size: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    if ra == rb {
        return;
    }
    let (big, small) = if size[ra] >= size[rb] { (ra, rb) } else { (rb, ra) };
    parent[small] = big;
    size[big] += size[small];
}

// ─── Tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame};
    use nalgebra::{Matrix3, Vector3};

    fn atom(el: &str, x: f64, y: f64, z: f64) -> Atom {
        Atom::new(el, Vector3::new(x, y, z))
    }

    fn cubic(frame_atoms: Vec<Atom>, l: f64) -> Frame {
        let cell = Cell::from_matrix(Matrix3::from_diagonal(&Vector3::new(l, l, l)));
        let mut f = Frame::with_cell(cell, [true; 3]);
        f.set_atoms(frame_atoms);
        f
    }

    #[test]
    fn connected_components_basic() {
        // 0-1, 2 孤立, 3-4-5 链
        let (id, n) = connected_components(6, &[(0, 1), (3, 4), (4, 5)]);
        assert_eq!(n, 3);
        assert_eq!(id[0], id[1]);
        assert_ne!(id[0], id[2]);
        assert_eq!(id[3], id[5]);
        assert_ne!(id[2], id[3]);
    }

    /// Review D-M17: a singular cell used to panic
    #[test]
    fn singular_cell_is_an_error() {
        let mut frame = cubic(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)], 20.0);
        frame.cell = Some(Cell::from_matrix(Matrix3::from_diagonal(&Vector3::new(20.0, 20.0, 0.0))));
        assert!(build_network_graph(&frame, "P", "O", 2.3).is_err());
    }

    #[test]
    fn two_formers_bridged_one_cluster() {
        // P – O – P，共享桥氧 → 1 个团簇
        let frame = cubic(vec![
            atom("P", 0.0, 0.0, 0.0),
            atom("O", 1.6, 0.0, 0.0),
            atom("P", 3.2, 0.0, 0.0),
        ], 20.0);
        let g = build_network_graph(&frame, "P", "O", 2.3).unwrap();
        assert_eq!(g.components.len(), 1);
        assert_eq!(g.components[0].len(), 2);
        assert_eq!(g.ligand_kind[0], LigandKind::Bridging);
        assert_eq!(g.former_qn, vec![1, 1]);
    }

    #[test]
    fn isolated_units_two_clusters() {
        // 两个孤立 P，各自一个非桥氧 → 2 个团簇
        let frame = cubic(vec![
            atom("P", 0.0, 0.0, 0.0),
            atom("O", 1.6, 0.0, 0.0),
            atom("P", 10.0, 0.0, 0.0),
            atom("O", 11.6, 0.0, 0.0),
        ], 30.0);
        let g = build_network_graph(&frame, "P", "O", 2.3).unwrap();
        assert_eq!(g.components.len(), 2);
        assert_eq!(g.ligand_kind[0], LigandKind::NonBridging);
        assert_eq!(g.former_qn, vec![0, 0]);
    }

    #[test]
    fn empty_when_no_ligand() {
        let frame = cubic(vec![atom("P", 0.0, 0.0, 0.0)], 20.0);
        let g = build_network_graph(&frame, "P", "O", 2.3).unwrap();
        assert!(g.components.is_empty());
        assert_eq!(g.former_global.len(), 1);
    }

    /// A chain of a million nodes: the recursive find went that deep and overflowed
    /// a thread's stack (2 MiB on rayon / spawned threads).
    #[test]
    fn long_chain_does_not_overflow_the_stack() {
        let n = 1_000_000;
        let edges: Vec<(usize, usize)> = (1..n).map(|i| (i - 1, i)).collect();
        let (ids, count) = std::thread::Builder::new().stack_size(256 * 1024)
            .spawn(move || connected_components(n, &edges)).unwrap().join().unwrap();
        assert_eq!(count, 1);
        assert!(ids.iter().all(|&c| c == 0));
        // Ids follow the order each component is first met
        let (ids, count) = connected_components(5, &[(3, 4), (1, 0)]);
        assert_eq!((ids, count), (vec![0, 0, 1, 2, 2], 3));
    }
}
