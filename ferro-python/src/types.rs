//! `PyTrajectory` — `#[pyclass]` 包装 `ferro_core::Trajectory`。
//!
//! 纯 Rust 库对 Python 零感知；所有转换逻辑集中在本 crate。

use ferro_core::Trajectory;
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;

use crate::pyerr;

/// 轨迹对象（单帧文件也用此类型）。
///
/// `skip_from_py_object`：所有绑定函数都按 `&PyTrajectory` 借用，没有按值提取的场景。
/// pyo3 0.29 起 `#[pyclass]` + `Clone` 的隐式 `FromPyObject` 需显式选择，
/// 而隐式实现会在每次提取时克隆整条轨迹 —— 对大轨迹是不该发生的深拷贝。
#[pyclass(name = "Trajectory", skip_from_py_object)]
#[derive(Clone)]
pub struct PyTrajectory {
    pub(crate) inner: Trajectory,
}

impl PyTrajectory {
    pub(crate) fn new(inner: Trajectory) -> Self {
        Self { inner }
    }

    /// Frame `index`, 0-based. Taken as `i64` so a negative number is an IndexError like one
    /// past the end; as `usize` it was pyo3's OverflowError (review 2026-11-13 C6-9). There is
    /// no counting from the end: `frame=-1` is not the last frame
    pub(crate) fn frame_ref(&self, index: i64) -> PyResult<&ferro_core::Frame> {
        usize::try_from(index).ok().and_then(|i| self.inner.frame(i)).ok_or_else(|| {
            PyIndexError::new_err(format!(
                "frame {index} out of range: the trajectory holds {} frame(s), numbered from 0",
                self.inner.n_frames()
            ))
        })
    }
}

/// The checks of `frame_indices` that need no trajectory, so `ferro-py` can run them before
/// reading the first file (`ferro._check_selection`); the one copy is in ferro-core.
pub(crate) fn check_selection(
    start: Option<usize>,
    end: Option<usize>,
    stride: Option<usize>,
    number: Option<usize>,
) -> PyResult<()> {
    Trajectory::check_selection(start.unwrap_or(0), end, stride, number).map_err(pyerr)
}

#[pymethods]
impl PyTrajectory {
    /// 帧数。
    fn n_frames(&self) -> usize {
        self.inner.n_frames()
    }

    /// 原子数（各帧一致时返回 `Some`，空轨迹返回 `None`）。
    fn n_atoms(&self) -> Option<usize> {
        self.inner.n_atoms()
    }

    /// 首帧出现的元素（按首现顺序去重）。
    fn elements(&self) -> Vec<String> {
        self.inner
            .first()
            .map(|f| f.unique_elements())
            .unwrap_or_default()
    }

    /// The atom positions of frame `frame` \[Å\], as a list of (x, y, z).
    fn positions(&self, frame: i64) -> PyResult<Vec<(f64, f64, f64)>> {
        let f = self.frame_ref(frame)?;
        Ok(f.positions().iter().map(|p| (p.x, p.y, p.z)).collect())
    }

    /// The element symbols of frame `frame`, in the order of `positions`.
    fn symbols(&self, frame: i64) -> PyResult<Vec<String>> {
        let f = self.frame_ref(frame)?;
        Ok(f.atoms().map(|a| a.element.to_string()).collect())
    }

    /// The cell of frame `frame` (rows a / b / c, Å); `None` for a non-periodic frame.
    fn cell(&self, frame: i64) -> PyResult<Option<Vec<Vec<f64>>>> {
        let f = self.frame_ref(frame)?;
        Ok(f.cell.as_ref().map(|c| {
            (0..3)
                .map(|i| (0..3).map(|j| c.matrix[(i, j)]).collect())
                .collect()
        }))
    }

    /// The total energy of frame `frame` \[eV\]; `None` when the file carries none.
    fn energy(&self, frame: i64) -> PyResult<Option<f64>> {
        Ok(self.frame_ref(frame)?.energy)
    }

    /// The force on each atom of frame `frame` \[eV/Å\], in the order of `positions`; `None` when absent.
    fn forces(&self, frame: i64) -> PyResult<Option<Vec<(f64, f64, f64)>>> {
        Ok(self.frame_ref(frame)?.forces()
            .map(|fs| fs.iter().map(|f| (f.x, f.y, f.z)).collect()))
    }

    /// The stress tensor of frame `frame` \[eV/Å³\], 3×3 row-major, **positive = compressive**
    /// (the CP2K / VASP / QE sign); `None` when absent.
    fn stress(&self, frame: i64) -> PyResult<Option<Vec<Vec<f64>>>> {
        Ok(self.frame_ref(frame)?.stress.as_ref().map(|s| {
            (0..3).map(|i| (0..3).map(|j| s[(i, j)]).collect()).collect()
        }))
    }

    /// The periodicity of frame `frame` along the three lattice vectors (a, b, c).
    fn pbc(&self, frame: i64) -> PyResult<(bool, bool, bool)> {
        let [a, b, c] = self.frame_ref(frame)?.pbc;
        Ok((a, b, c))
    }

    /// 仅保留尾部 `n` 帧的新轨迹。
    fn tail(&self, n: usize) -> PyTrajectory {
        PyTrajectory::new(self.inner.tail(n))
    }

    /// 选帧，语义同 `ferro convert` 的 `--start/--end/--stride/--number`：0 起、两端闭区间，
    /// 默认全部帧；`number` 在区间内均匀取（两端都取），与 `stride` 互斥。返回原帧号。
    ///
    /// The checks and the selection itself are ferro-core's (`Trajectory::check_selection`), the
    /// same call `ferro convert` makes (review 2026-11-06 A7-2)
    #[pyo3(signature = (start = None, end = None, stride = None, number = None))]
    fn frame_indices(
        &self,
        start: Option<usize>,
        end: Option<usize>,
        stride: Option<usize>,
        number: Option<usize>,
    ) -> PyResult<Vec<usize>> {
        check_selection(start, end, stride, number)?;
        let s = start.unwrap_or(0);
        let idx = match number {
            Some(n) => self.inner.spread_indices(s, end, n),
            None => self.inner.select_indices(s, end, stride.unwrap_or(1)),
        };
        if idx.is_empty() {
            return Err(pyerr(format!(
                "no frames selected: the trajectory holds {} frame(s), start {s} selects none",
                self.inner.n_frames()
            )));
        }
        Ok(idx)
    }

    /// A new trajectory of the given frames, by their numbers here; one out of range, negative
    /// included, is an IndexError rather than skipped.
    fn subset(&self, indices: Vec<i64>) -> PyResult<PyTrajectory> {
        // Checked and converted in one place: frame_ref has refused a negative before the cast
        let indices = indices.iter().map(|&i| self.frame_ref(i).map(|_| i as usize)).collect::<PyResult<Vec<_>>>()?;
        Ok(PyTrajectory::new(self.inner.subset(&indices)))
    }

    fn __len__(&self) -> usize {
        self.inner.n_frames()
    }

    fn __repr__(&self) -> String {
        format!(
            "Trajectory(frames={}, atoms={})",
            self.inner.n_frames(),
            self.inner
                .n_atoms()
                .map(|n| n.to_string())
                .unwrap_or_else(|| "?".into()),
        )
    }
}
