// SPDX-License-Identifier: MIT OR Apache-2.0
#[test]
fn graph_and_tradeoffs() {
    assert_eq!(
        topology::prune_leaves(5, &[(0, 1), (1, 2), (1, 3), (3, 4)], &[0, 2]),
        [(0, 1), (1, 2)]
    );
    assert_eq!(topology::pareto(&[[1., 3.], [2., 4.], [3., 1.]]), [0, 2]);
}
