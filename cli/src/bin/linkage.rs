// SPDX-License-Identifier: MIT OR Apache-2.0
//! Synthetic frame for the JSON-driven sizing command.
use serde_json::json;
fn main() {
    let mut force = vec![0.; 18];
    force[13] = -1.;
    let mut obs = vec![0.; 18];
    obs[13] = 1.;
    obs[7] = -1.;
    let mut supports = vec![0.; 18];
    supports[..6].fill(1e7);
    let frame = json!({"nodes":[[0,0,0],[3,2,0],[7,0,1]],"edges":[[0,1,0.4,false,900],[1,2,0.4,false,900],[0,2,0.4,false,900]],"loads":[force],"obs":[obs],"springs":supports,"optical":0.5,"budget":0.6,"steps":9});
    println!("{frame}")
}
