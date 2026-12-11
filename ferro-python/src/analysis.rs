//! 分析绑定（g(r) / MSD）。返回 `dict[str, list[float]]`。

use ferro_analysis::{calc_gr, calc_msd, sorted_keys, GrParams, GroupBy, MsdParams};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyDict};

use crate::pyerr;
use crate::types::PyTrajectory;

/// The radial distribution function and directed coordination number of one pair.
///
/// `a` is the centre, `b` the neighbour, and the order matters: `cn` counts the `b` around
/// each `a`. `by="element"` (the default) groups by element, `by="label"` by site label.
///
/// Returns a dict: `"r"` -> bin centres; `"<a>-<b>_gr"`; `"<a>-<b>_cn"`.
/// Defaults are those of `ferro traj gr`: `r_max` is clamped to each box's minimum-image bound
/// (half the smallest interplanar spacing), as on the CLI (review 2026-11-06 D10).
#[pyfunction]
#[pyo3(signature = (traj, a, b, by="element", r_max=10.005, dr=0.002, r_min=0.001))]
// The parameters are the Python signature, and `py` the GIL token every binding takes
#[allow(clippy::too_many_arguments)]
fn gr_pair<'py>(
    py: Python<'py>,
    traj: &PyTrajectory,
    a: &str,
    b: &str,
    by: &str,
    r_max: f64,
    dr: f64,
    r_min: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let mut res = run_gr(py, traj, by, r_max, dr, r_min)?;
    let key = format!("{a}-{b}");
    let g = res.gr.remove(&key).ok_or_else(|| {
        pyo3::exceptions::PyKeyError::new_err(format!(
            "pair '{key}' not present; available types: {:?}", res.elements
        ))
    })?;
    let cn = res.cn.remove(&key).expect("gr and cn have the same pairs");

    // Built in this order, not from a HashMap, whose order changed from call to call and
    // the columns of pd.DataFrame(...) with it (review 2026-12-10 F7-1)
    [("r".to_string(), res.r), (format!("{key}_gr"), g), (format!("{key}_cn"), cn)].into_py_dict(py)
}

/// g(r) and CN(r) of every ordered pair, all pairs in one pass.
///
/// Returns a dict: `"r"`, and `"<A>-<B>_gr"` / `"<A>-<B>_cn"` for each ordered pair.
/// n types give n² pairs; `gr` is symmetric (`A-B` equals `B-A`), `cn` is directed.
#[pyfunction]
#[pyo3(signature = (traj, by="element", r_max=10.005, dr=0.002, r_min=0.001))]
fn gr_all<'py>(
    py: Python<'py>,
    traj: &PyTrajectory,
    by: &str,
    r_max: f64,
    dr: f64,
    r_min: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let mut res = run_gr(py, traj, by, r_max, dr, r_min)?;

    // "r", then each pair's gr and cn, pairs in the order of `ferro traj gr`'s columns: by Z,
    // then symbol, of the centre and then the neighbour (gr and cn hold the same keys)
    let mut out = vec![("r".to_string(), std::mem::take(&mut res.r))];
    for k in sorted_keys(&res.gr) {
        let (g, cn) = (res.gr.remove(&k), res.cn.remove(&k));
        out.push((format!("{k}_gr"), g.expect("a key of gr")));
        out.push((format!("{k}_cn"), cn.expect("gr and cn have the same pairs")));
    }
    out.into_py_dict(py)
}

/// The computation `gr_pair` and `gr_all` share.
fn run_gr(
    py: Python<'_>,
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
    py.detach(|| calc_gr(&traj.inner, &params)).map_err(pyerr)
}

/// Mean squared displacement MSD(t): each lag averaged over every time origin (FFT), a
/// periodic system unwrapped by TOR.
///
/// Returns a dict: `"time"` \[fs\], `"msd"` (the total), `"msd_x"/"msd_y"/"msd_z"` (the
/// Cartesian parts, which sum to the total). `max_lag` defaults to half the frame count.
///
/// `dt` = the interval between stored frames \[fs\] (MD step × dump interval), required, as
/// the CLI's `--dt` is: a wrong default would rescale the whole time axis without a word. A
/// trajectory with step numbers is first checked for evenly spaced, unrepeated frames.
#[pyfunction]
#[pyo3(signature = (traj, dt, max_lag=None, elements=None))]
fn msd(
    py: Python<'_>,
    traj: &PyTrajectory,
    dt: f64,
    max_lag: Option<usize>,
    elements: Option<Vec<String>>,
) -> PyResult<MsdCurves> {
    let params = MsdParams { max_lag, dt, elements, fit_range: None };
    let res = py.detach(|| calc_msd(&traj.inner, &params)).map_err(pyerr)?;
    Ok(MsdCurves { time: res.time, msd: res.msd, msd_x: res.msd_x, msd_y: res.msd_y, msd_z: res.msd_z })
}

/// `msd`'s result, a dict in Python with the fields as keys, in this order.
#[derive(IntoPyObject)]
struct MsdCurves {
    time: Vec<f64>,
    msd: Vec<f64>,
    msd_x: Vec<f64>,
    msd_y: Vec<f64>,
    msd_z: Vec<f64>,
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(gr_pair, m)?)?;
    m.add_function(wrap_pyfunction!(gr_all, m)?)?;
    m.add_function(wrap_pyfunction!(msd, m)?)?;
    Ok(())
}
