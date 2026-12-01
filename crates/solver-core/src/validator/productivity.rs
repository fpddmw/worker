use serde::{Deserialize, Serialize};
use suitesparse_ffi::CscMatrix;

const NONPRODUCTIVE_TOLERANCE: f64 = 1e-12;
const MAX_ITERATIONS: usize = 2_048;

/// Feedback classification for a nonnegative supply matrix.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ProductivityStatus {
    Productive,
    WarningHighFeedback,
    StrictBlockedFeedback,
    NonProductive,
    SignedOrUnsupported,
}

/// A nonzero supply coefficient, in original matrix coordinates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SccEdge {
    pub provider: usize,
    pub consumer: usize,
    pub coefficient: f64,
}

/// Diagnostic for a component that contains feedback.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SccBlockDiagnostic {
    pub nodes: Vec<usize>,
    pub edges: Vec<SccEdge>,
    pub rho: Option<f64>,
    pub rho_bounds: Option<[f64; 2]>,
    pub status: ProductivityStatus,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SccProductivityReport {
    pub status: ProductivityStatus,
    /// None when the graph cannot be classified, or a block radius is unavailable.
    pub max_rho: Option<f64>,
    pub nonproductive_tolerance: f64,
    pub blocks: Vec<SccBlockDiagnostic>,
}

/// Inspect a square technosphere in the explicit convention `M = I - T`.
///
/// Row indices are providers and column indices are consumers. The diagnostic
/// accepts only nonnegative `T` (including feedback represented on the
/// diagonal). It neither factorizes nor modifies the matrix.
#[must_use]
pub fn preflight_scc_productivity(matrix: &CscMatrix) -> SccProductivityReport {
    let unsupported = SccProductivityReport {
        status: ProductivityStatus::SignedOrUnsupported,
        max_rho: None,
        nonproductive_tolerance: NONPRODUCTIVE_TOLERANCE,
        blocks: Vec::new(),
    };
    if matrix.nrows != matrix.ncols || matrix.validate().is_err() {
        return unsupported;
    }
    // Validated CSC dimensions, row indices, and column pointers are nonnegative.
    let n = usize::try_from(matrix.ncols).expect("validated column count");
    let mut graph = vec![Vec::new(); n];
    for (consumer, outgoing) in graph.iter_mut().enumerate() {
        let mut diagonal = 1.0;
        let start = usize::try_from(matrix.col_ptr[consumer]).expect("validated column start");
        let end = usize::try_from(matrix.col_ptr[consumer + 1]).expect("validated column end");
        for index in start..end {
            let provider = usize::try_from(matrix.row_idx[index]).expect("validated row index");
            let value = matrix.values[index];
            if !value.is_finite() {
                return unsupported;
            }
            if provider == consumer {
                diagonal -= value;
            } else if value < 0.0 {
                outgoing.push((provider, -value));
            } else if value > 0.0 {
                return unsupported;
            }
        }
        if diagonal < 0.0 {
            return unsupported;
        }
        if diagonal > 0.0 {
            outgoing.push((consumer, diagonal));
        }
    }

    let mut blocks = Vec::new();
    let mut local = vec![usize::MAX; n];
    for nodes in tarjan(&graph) {
        for (index, &node) in nodes.iter().enumerate() {
            local[node] = index;
        }
        let mut edges = Vec::new();
        let mut coefficients = Vec::new();
        for (consumer_local, &consumer) in nodes.iter().enumerate() {
            for &(provider, coefficient) in &graph[consumer] {
                let provider_local = local[provider];
                if provider_local != usize::MAX {
                    edges.push(SccEdge {
                        provider,
                        consumer,
                        coefficient,
                    });
                    coefficients.push((provider_local, consumer_local, coefficient));
                }
            }
        }
        for &node in &nodes {
            local[node] = usize::MAX;
        }
        if edges.is_empty() {
            continue;
        }
        let bounds = radius_bounds(nodes.len(), &coefficients);
        let status = bounds
            .filter(|[lo, hi]| classify(*lo) == classify(*hi))
            .map_or(ProductivityStatus::SignedOrUnsupported, |[lo, _]| {
                classify(lo)
            });
        blocks.push(SccBlockDiagnostic {
            nodes,
            edges,
            rho: bounds.map(|[lo, hi]| lo + (hi - lo) * 0.5),
            rho_bounds: bounds,
            status,
        });
    }
    let status = if blocks
        .iter()
        .any(|b| b.status == ProductivityStatus::NonProductive)
    {
        ProductivityStatus::NonProductive
    } else {
        blocks
            .iter()
            .map(|b| b.status)
            .max()
            .unwrap_or(ProductivityStatus::Productive)
    };
    let max_rho = blocks.iter().try_fold(0.0_f64, |largest, block| {
        block.rho.map(|rho| largest.max(rho))
    });
    SccProductivityReport {
        status,
        max_rho,
        nonproductive_tolerance: NONPRODUCTIVE_TOLERANCE,
        blocks,
    }
}

fn classify(rho: f64) -> ProductivityStatus {
    if rho >= 1.0 - NONPRODUCTIVE_TOLERANCE {
        ProductivityStatus::NonProductive
    } else if rho >= 0.80 {
        ProductivityStatus::StrictBlockedFeedback
    } else if rho >= 0.70 {
        ProductivityStatus::WarningHighFeedback
    } else {
        ProductivityStatus::Productive
    }
}

/// Iterative Tarjan traversal, so a long supply chain does not use the call stack.
fn tarjan(graph: &[Vec<(usize, f64)>]) -> Vec<Vec<usize>> {
    let mut index = vec![usize::MAX; graph.len()];
    let mut low = index.clone();
    let mut on_stack = vec![false; graph.len()];
    let mut stack = Vec::new();
    let mut dfs = Vec::new();
    let mut components = Vec::new();
    let mut next_index = 0;
    for root in 0..graph.len() {
        if index[root] != usize::MAX {
            continue;
        }
        dfs.push((root, 0));
        while let Some((node, next)) = dfs.last_mut() {
            let node = *node;
            if index[node] == usize::MAX {
                index[node] = next_index;
                low[node] = next_index;
                next_index += 1;
                stack.push(node);
                on_stack[node] = true;
            }
            if let Some(&(neighbor, _)) = graph[node].get(*next) {
                *next += 1;
                if index[neighbor] == usize::MAX {
                    dfs.push((neighbor, 0));
                } else if on_stack[neighbor] {
                    low[node] = low[node].min(index[neighbor]);
                }
                continue;
            }
            dfs.pop();
            if let Some(&(parent, _)) = dfs.last() {
                low[parent] = low[parent].min(low[node]);
            }
            if low[node] == index[node] {
                let start = stack
                    .iter()
                    .rposition(|&candidate| candidate == node)
                    .expect("a component root remains on the Tarjan stack");
                let mut nodes = stack.split_off(start);
                for &member in &nodes {
                    on_stack[member] = false;
                }
                nodes.sort_unstable();
                components.push(nodes);
            }
        }
    }
    components.sort_unstable_by_key(|nodes| nodes[0]);
    components
}

fn radius_bounds(n: usize, entries: &[(usize, usize, f64)]) -> Option<[f64; 2]> {
    if n <= 2 {
        let mut coefficients = [[0.0_f64; 2]; 2];
        for &(row, col, value) in entries {
            coefficients[row][col] = value;
        }
        let [[diagonal_left, upper], [lower, diagonal_right]] = coefficients;
        // Splitting factors avoids overflow in b*c and in (a+d).
        let rho = (diagonal_left * 0.5 + diagonal_right * 0.5)
            + ((diagonal_left - diagonal_right) * 0.5).hypot(upper.sqrt() * lower.sqrt());
        return rho.is_finite().then_some([rho, rho]);
    }

    let scale = entries
        .iter()
        .map(|(_, _, value)| *value)
        .fold(0.0, f64::max);
    let mut x = vec![1.0; n];
    let mut y = vec![0.0; n];
    let mut lower = 0.0_f64;
    let mut upper = f64::INFINITY;
    for _ in 0..MAX_ITERATIONS {
        y.fill(0.0);
        for &(row, col, value) in entries {
            y[row] += (value / scale) * x[col];
        }
        let mut lo = f64::INFINITY;
        let mut hi = 0.0_f64;
        let mut norm = 0.0_f64;
        for (a, b) in x.iter().zip(y.iter_mut()) {
            let ratio = *b / *a;
            lo = lo.min(ratio);
            hi = hi.max(ratio);
            *b += *a; // Shift by identity to handle periodic components.
            norm = norm.max(*b);
        }
        lower = lower.max(lo * scale);
        upper = upper.min(hi * scale);
        if upper - lower <= 1e-13 * upper {
            break;
        }
        for (a, b) in x.iter_mut().zip(&y) {
            *a = (*b / norm).max(f64::MIN_POSITIVE);
        }
    }
    (lower.is_finite() && upper.is_finite()).then_some([lower.min(upper), upper])
}

#[cfg(test)]
mod tests {
    use super::*;
    use suitesparse_ffi::MatrixTriplet;

    fn preflight(n: i32, feedback: &[(i32, i32, f64)]) -> SccProductivityReport {
        let entries = (0..n)
            .map(|i| MatrixTriplet {
                row: i,
                col: i,
                value: 1.0,
            })
            .chain(feedback.iter().map(|&(row, col, value)| MatrixTriplet {
                row,
                col,
                value: -value,
            }));
        preflight_scc_productivity(&CscMatrix::from_triplet_iter(n, n, entries, 0.0).unwrap())
    }

    #[test]
    fn unit_diagonal_does_not_certify_two_cycle() {
        for (feedback, rho) in [(1.25, 1.25_f64.sqrt()), (1.0, 1.0)] {
            let report = preflight(2, &[(0, 1, 1.0), (1, 0, feedback)]);
            assert_eq!(report.status, ProductivityStatus::NonProductive);
            assert!((report.max_rho.unwrap() - rho).abs() < 1e-14);
            assert_eq!(report.blocks[0].nodes, vec![0, 1]);
            assert_eq!(report.blocks[0].edges.len(), 2);
        }
    }

    #[test]
    fn single_node_feedback_thresholds_and_nonpositive_diagonal() {
        for (rho, status) in [
            (0.75, ProductivityStatus::WarningHighFeedback),
            (0.85, ProductivityStatus::StrictBlockedFeedback),
            (1.05, ProductivityStatus::NonProductive),
        ] {
            let report = preflight(1, &[(0, 0, rho)]);
            assert_eq!(report.status, status);
            assert_eq!(report.max_rho, Some(rho));
        }
    }

    #[test]
    fn productive_multiscale_dag_and_signed_operator() {
        let report = preflight(3, &[(0, 1, 1e-22), (1, 2, 1e9)]);
        assert_eq!(report.status, ProductivityStatus::Productive);
        assert_eq!(report.max_rho, Some(0.0));
        assert_eq!(report.blocks, []);
        assert_eq!(
            preflight(2, &[(0, 1, -1.0)]).status,
            ProductivityStatus::SignedOrUnsupported
        );
    }

    #[test]
    fn iterative_bounds_cover_periodic_component() {
        let report = preflight(4, &[(0, 1, 0.5), (1, 2, 1.0), (2, 0, 0.8), (2, 3, 1e9)]);
        let [lo, hi] = report.blocks[0].rho_bounds.unwrap();
        let expected = 0.4_f64.cbrt();
        assert!(lo <= expected + 1e-14 && hi >= expected - 1e-14);
        assert!(hi - lo < 1e-10);
        assert_eq!(report.status, ProductivityStatus::WarningHighFeedback);
    }
}
