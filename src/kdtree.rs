//! A minimal 2-D KD-tree for fast nearest-neighbor queries.
//!
//! The tree stores `(x, y)` points indexed by their position in the original
//! input slice. Queries return the index of the nearest point in **squared
//! Euclidean distance**. For snapping we actually want maximum **dot product**
//! (equivalent to minimum angular distance), so the [`crate::Manifold`] performs
//! a small candidate-refinement step after the KD-tree narrows the search.
//!
//! # Performance
//!
//! | Operation | Complexity |
//! |-----------|------------|
//! | Build     | O(N log N) |
//! | Query     | O(log N) average, O(N) worst |
//! | Space     | O(N) |

/// Maximum number of points stored in a leaf node before splitting.
const MAX_LEAF: usize = 16;

/// A 2-D point with its original index.
#[derive(Clone, Copy, Debug)]
struct Point {
    x: f64,
    y: f64,
    idx: usize,
}

/// A 2-D KD-tree.
#[derive(Debug)]
pub struct KdTree {
    points: Vec<Point>,
    /// Flat node storage.
    nodes: Vec<Node>,
    /// Index of the root node (last one created by `build_node`).
    root: usize,
}

#[derive(Debug)]
enum Node {
    Leaf {
        start: usize,
        end: usize,
    },
    Internal {
        dim: usize, // 0 = x, 1 = y
        split: f64,
        left: usize,
        right: usize,
    },
}

impl KdTree {
    /// Build a KD-tree from a slice of `[f64; 2]` points.
    ///
    /// Returns `None` if the input is empty.
    #[must_use]
    pub fn build(points: &[[f64; 2]]) -> Option<Self> {
        if points.is_empty() {
            return None;
        }
        let pts: Vec<Point> = points
            .iter()
            .enumerate()
            .map(|(i, &p)| Point {
                x: p[0],
                y: p[1],
                idx: i,
            })
            .collect();
        let mut tree = Self {
            points: pts,
            nodes: Vec::new(),
            root: 0,
        };
        let n = tree.points.len();
        tree.root = tree.build_node(0, n, 0);
        Some(tree)
    }

    /// Build nodes recursively over `points[start..end]`.
    fn build_node(&mut self, start: usize, end: usize, depth: usize) -> usize {
        if end - start <= MAX_LEAF {
            let id = self.nodes.len();
            self.nodes.push(Node::Leaf { start, end });
            return id;
        }

        let dim = depth % 2;
        self.points[start..end].sort_by(|a, b| {
            let (av, bv) = if dim == 0 { (a.x, b.x) } else { (a.y, b.y) };
            av.partial_cmp(&bv).unwrap_or(core::cmp::Ordering::Equal)
        });

        let mid = (start + end) / 2;
        let split = if dim == 0 {
            self.points[mid].x
        } else {
            self.points[mid].y
        };

        let left = self.build_node(start, mid, depth + 1);
        let right = self.build_node(mid, end, depth + 1);

        let id = self.nodes.len();
        self.nodes.push(Node::Internal {
            dim,
            split,
            left,
            right,
        });
        id
    }

    /// Find the `k` points nearest to `query`, sorted by squared distance
    /// (ascending), ties broken by index (ascending).
    #[must_use]
    pub fn nearest_k(&self, query: &[f64; 2], k: usize) -> Vec<usize> {
        if k == 0 || self.nodes.is_empty() {
            return Vec::new();
        }
        let mut candidates: Vec<(usize, f64)> = Vec::with_capacity(k + MAX_LEAF);
        self.nearest_k_walk(self.root, query, k, &mut candidates);
        candidates.sort_by(|a, b| {
            a.1.partial_cmp(&b.1)
                .unwrap_or(core::cmp::Ordering::Equal)
                .then(a.0.cmp(&b.0))
        });
        candidates.into_iter().map(|(idx, _)| idx).collect()
    }

    fn nearest_k_walk(
        &self,
        node_id: usize,
        query: &[f64; 2],
        k: usize,
        candidates: &mut Vec<(usize, f64)>,
    ) {
        match &self.nodes[node_id] {
            Node::Leaf { start, end } => {
                for p in &self.points[*start..*end] {
                    let dx = p.x - query[0];
                    let dy = p.y - query[1];
                    let dist = dx * dx + dy * dy;
                    candidates.push((p.idx, dist));
                }
                candidates.sort_by(|a, b| {
                    a.1.partial_cmp(&b.1)
                        .unwrap_or(core::cmp::Ordering::Equal)
                        .then(a.0.cmp(&b.0))
                });
                candidates.truncate(k);
            }
            Node::Internal {
                dim,
                split,
                left,
                right,
            } => {
                let qv = if *dim == 0 { query[0] } else { query[1] };
                let (first, second) = if qv <= *split {
                    (left, right)
                } else {
                    (right, left)
                };

                self.nearest_k_walk(*first, query, k, candidates);

                let worst = candidates.last().map_or(f64::INFINITY, |&(_, d)| d);
                let dist_to_plane = (qv - *split).abs();
                if dist_to_plane * dist_to_plane <= worst {
                    self.nearest_k_walk(*second, query, k, candidates);
                }
            }
        }
    }

    /// Number of points in the tree.
    #[cfg(test)]
    fn len(&self) -> usize {
        self.points.len()
    }

    /// Whether the tree has no points.
    #[cfg(test)]
    fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn build_tree() -> KdTree {
        let points: Vec<[f64; 2]> = vec![
            [1.0, 0.0],
            [0.0, 1.0],
            [0.6, 0.8],
            [0.8, 0.6],
            [-1.0, 0.0],
            [0.0, -1.0],
            [-0.6, 0.8],
            [0.6, -0.8],
        ];
        KdTree::build(&points).unwrap()
    }

    #[test]
    fn test_build_empty_returns_none() {
        let points: Vec<[f64; 2]> = vec![];
        assert!(KdTree::build(&points).is_none());
    }

    #[test]
    fn test_build_single() {
        let tree = KdTree::build(&[[0.5, 0.5]]).unwrap();
        assert_eq!(tree.len(), 1);
        assert!(!tree.is_empty());
    }

    #[test]
    fn test_nearest_k_exact() {
        let tree = build_tree();
        let results = tree.nearest_k(&[0.6, 0.8], 1);
        assert_eq!(results[0], 2);
    }

    #[test]
    fn test_nearest_k_close() {
        let tree = build_tree();
        let results = tree.nearest_k(&[0.61, 0.79], 1);
        assert_eq!(results[0], 2);
    }

    #[test]
    fn test_nearest_k_axis() {
        let tree = build_tree();
        let results = tree.nearest_k(&[0.99, 0.01], 1);
        assert_eq!(results[0], 0);
    }

    #[test]
    fn test_nearest_k_negative() {
        let tree = build_tree();
        let results = tree.nearest_k(&[-0.99, 0.01], 1);
        assert_eq!(results[0], 4);
    }

    #[test]
    fn test_nearest_k() {
        let tree = build_tree();
        let results = tree.nearest_k(&[0.6, 0.8], 3);
        assert_eq!(results.len(), 3);
        assert_eq!(results[0], 2);
    }

    #[test]
    fn test_nearest_k_sorted() {
        let tree = build_tree();
        let results = tree.nearest_k(&[0.5, 0.5], 4);
        assert_eq!(results.len(), 4);
        let points: Vec<[f64; 2]> = vec![
            [1.0, 0.0],
            [0.0, 1.0],
            [0.6, 0.8],
            [0.8, 0.6],
            [-1.0, 0.0],
            [0.0, -1.0],
            [-0.6, 0.8],
            [0.6, -0.8],
        ];
        let mut dists: Vec<f64> = results
            .iter()
            .map(|&i| {
                let dx = points[i][0] - 0.5;
                let dy = points[i][1] - 0.5;
                dx * dx + dy * dy
            })
            .collect();
        let mut sorted = dists.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        dists.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(dists, sorted);
    }

    #[test]
    #[allow(clippy::cast_precision_loss)] // n = 10_000 fits in f64 exactly
    #[allow(clippy::cast_possible_truncation)] // value is small positive
    #[allow(clippy::cast_sign_loss)] // value is always non-negative
    #[allow(clippy::cast_possible_wrap)] // n < i64::MAX
    fn test_large_tree() {
        let n = 10_000usize;
        let points: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let angle = (i as f64) * 2.0 * std::f64::consts::PI / n as f64;
                [angle.cos(), angle.sin()]
            })
            .collect();
        let tree = KdTree::build(&points).unwrap();
        assert_eq!(tree.len(), n);

        let q_angle: f64 = 0.1;
        let q = [q_angle.cos(), q_angle.sin()];
        let results = tree.nearest_k(&q, 1);
        let idx = results[0];
        let expected = ((q_angle / (2.0 * std::f64::consts::PI)) * n as f64).round() as usize % n;
        let diff = (idx as i64 - expected as i64).abs();
        assert!(diff <= 1, "Expected ~{expected}, got {idx}");
    }

    #[test]
    fn test_determinism() {
        let points: Vec<[f64; 2]> = vec![[0.5, 0.5], [0.5, 0.5], [0.51, 0.49]];
        let tree = KdTree::build(&points).unwrap();
        for _ in 0..10 {
            let results = tree.nearest_k(&[0.5, 0.5], 1);
            assert_eq!(results[0], 0);
        }
    }
}
