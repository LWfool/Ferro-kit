//! 分析绑定（g(r) / MSD）。返回 `dict[str, list[float]]`。

use ferro_analysis::{calc_gr, calc_msd, sorted_keys, GrParams, GroupBy, MsdParams};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyDict};

use crate::pyerr;
use crate::types::PyTrajectory;

/// 单个配对的径向分布函数与有向配位数。
///
/// `a` 为中心原子，`b` 为近邻原子，顺序有意义：`cn` 是每个 `a` 周围的 `b` 数。
/// `by="element"`（默认）按元素分组，`by="label"` 按位点标签分组。
///
/// 返回字典：`"r"` → bin 中心；`"<a>-<b>_gr"`；`"<a>-<b>_cn"`。
/// Defaults are those of `ferro traj gr`: `r_max` is clamped to each box's minimum-image bound
/// (half the smallest interplanar spacing), as on the CLI (review 2026-11-06 D10).
#[pyfunction]
#[pyo3(signature = (traj, a, b, by="element", r_max=10.005, dr=0.002, r_min=0.001))]
fn gr_pair(
    traj: &PyTrajectory,
    a: &str,
    b: &str,
    by: &str,
    r_max: f64,
    dr: f64,
    r_min: f64,
) -> PyResult<Py<PyDict>> {
    let mut res = run_gr(traj, by, r_max, dr, r_min)?;
    let key = format!("{a}-{b}");
    let g = res.gr.remove(&key).ok_or_else(|| {
        pyo3::exceptions::PyKeyError::new_err(format!(
            "pair '{key}' not present; available types: {:?}", res.elements
        ))
    })?;
    let cn = res.cn.remove(&key).expect("gr and cn have the same pairs");

    // Built in this order, not from a HashMap, whose order changed from call to call and
    // the columns of pd.DataFrame(...) with it (review 2026-12-10 F7-1)
    let out = [("r".to_string(), res.r), (format!("{key}_gr"), g), (format!("{key}_cn"), cn)];
    Python::attach(|py| Ok(out.into_py_dict(py)?.unbind()))
}

/// 全部有序配对的 g(r) 与 CN(r)（一次遍历算出所有对）。
///
/// 返回字典：`"r"`，以及每个有序对的 `"<A>-<B>_gr"` / `"<A>-<B>_cn"`。
/// n 个类型给出 n² 个配对；`gr` 对称（`A-B` 与 `B-A` 相同），`cn` 有向。
#[pyfunction]
#[pyo3(signature = (traj, by="element", r_max=10.005, dr=0.002, r_min=0.001))]
fn gr_all(
    traj: &PyTrajectory,
    by: &str,
    r_max: f64,
    dr: f64,
    r_min: f64,
) -> PyResult<Py<PyDict>> {
    let mut res = run_gr(traj, by, r_max, dr, r_min)?;

    // "r", then each pair's gr and cn, pairs in the order of `ferro traj gr`'s columns: by Z,
    // then symbol, of the centre and then the neighbour (gr and cn hold the same keys)
    let mut out = vec![("r".to_string(), std::mem::take(&mut res.r))];
    for k in sorted_keys(&res.gr) {
        let (g, cn) = (res.gr.remove(&k), res.cn.remove(&k));
        out.push((format!("{k}_gr"), g.expect("a key of gr")));
        out.push((format!("{k}_cn"), cn.expect("gr and cn have the same pairs")));
    }
    Python::attach(|py| Ok(out.into_py_dict(py)?.unbind()))
}

/// `gr_pair` / `gr_all` 共用的计算入口。
fn run_gr(
    traj: &PyTrajectory,
    by: &str,
    r_max: f64,
    dr: f64,
    r_min: f64,
) -> PyResult<ferro_analysis::GrResult> {
    let group_by = match by {
        "element" => GroupBy::Element,
        "label" => GroupBy::Label,
        other => {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "by must be 'element' or 'label', got '{other}'"
            )))
        }
    };
    let params = GrParams { r_min, r_max, dr, group_by };
    // The binning is the long part; other Python threads run meanwhile
    Python::attach(|py| py.detach(|| calc_gr(&traj.inner, &params))).map_err(pyerr)
}

/// 均方位移 MSD(t)：每个 lag 对全部时间原点平均（FFT），周期体系按 TOR 解包裹。
///
/// 返回字典：`"time"` \[fs\]、`"msd"`（总）、`"msd_x"/"msd_y"/"msd_z"`（笛卡尔分量，
/// 三者之和等于总量）。`max_lag` 默认取帧数的一半。
///
/// `dt` = 存储帧间隔 \[fs\]（MD 步长 × dump 间隔），必填，与 CLI 的 `--dt` 同一口径：
/// 默认值猜错时整条时间轴静默缩放。带步号的轨迹先查帧等间隔、不重复。
#[pyfunction]
#[pyo3(signature = (traj, dt, max_lag=None, elements=None))]
fn msd<'py>(
    py: Python<'py>,
    traj: &PyTrajectory,
    dt: f64,
    max_lag: Option<usize>,
    elements: Option<Vec<String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let params = MsdParams { max_lag, dt, elements, fit_range: None };
    let res = py.detach(|| calc_msd(&traj.inner, &params)).map_err(pyerr)?;

    [("time", res.time), ("msd", res.msd), ("msd_x", res.msd_x), ("msd_y", res.msd_y), ("msd_z", res.msd_z)]
        .into_py_dict(py)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(gr_pair, m)?)?;
    m.add_function(wrap_pyfunction!(gr_all, m)?)?;
    m.add_function(wrap_pyfunction!(msd, m)?)?;
    Ok(())
}
