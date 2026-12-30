// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Constraint/cone atom kind used by the shortest-path MOI bridge graph.
#derive(Eq, Debug)
pub(all) enum AtomKind {
  Zero
  NonNeg
  NonPos
  Interval
  Soc
  RotatedSoc
  Exp
  Power
  Psd
  LinearLe
  LinearGe
  LinearEq
}

///|
/// Weighted directed bridge transformation edge from `src` to `dst`.
#derive(Eq, Debug)
pub(all) struct BridgeEdge {
  name : String
  src : AtomKind
  dst : AtomKind
  cost : Int32
}

///|
/// Weighted directed bridge graph computing lowest-cost constraint reformulation paths.
#derive(Debug)
pub struct BridgeGraph {
  edges : Array[BridgeEdge]
}

///|
/// Create an empty `BridgeGraph`.
pub fn BridgeGraph::new() -> BridgeGraph {
  { edges: [], }
}

///|
/// Register a directed rewrite edge in the bridge graph.
pub fn BridgeGraph::add_edge(
  self : BridgeGraph,
  name : String,
  src : AtomKind,
  dst : AtomKind,
  cost~ : Int32 = 1,
) -> Unit {
  self.edges.push({ name, src, dst, cost: if cost < 1 { 1 } else { cost }, })
}

///|
/// Build the standard MOI-style constraint/cone bridge graph.
pub fn BridgeGraph::default_moi_graph() -> BridgeGraph {
  let g = BridgeGraph::new()
  g.add_edge("NonPosToNonNeg", NonPos, NonNeg, cost=1)
  g.add_edge("LinearGeToLe", LinearGe, LinearLe, cost=1)
  g.add_edge("LinearLeToNonNeg", LinearLe, NonNeg, cost=1)
  g.add_edge("LinearEqToZero", LinearEq, Zero, cost=1)
  g.add_edge("IntervalToNonNeg", Interval, NonNeg, cost=2)
  g.add_edge("RotatedSocToSoc", RotatedSoc, Soc, cost=1)
  g.add_edge("SocToRotatedSoc", Soc, RotatedSoc, cost=1)
  g.add_edge("ZeroToNonNeg", Zero, NonNeg, cost=2)
  g.add_edge("PsdToSoc2x2", Psd, RotatedSoc, cost=4)
  g
}

///|
fn atom_idx(a : AtomKind) -> Int32 {
  match a {
    Zero => 0
    NonNeg => 1
    NonPos => 2
    Interval => 3
    Soc => 4
    RotatedSoc => 5
    Exp => 6
    Power => 7
    Psd => 8
    LinearLe => 9
    LinearGe => 10
    LinearEq => 11
  }
}

///|
/// Find the minimum-cost sequence of bridge edges from `src` to any supported atom in `targets`.
pub fn BridgeGraph::shortest_path(
  self : BridgeGraph,
  src : AtomKind,
  targets : Array[AtomKind],
) -> Array[BridgeEdge]? {
  let n_atoms = 12
  let src_i = atom_idx(src)
  for t in targets {
    if t == src {
      return Some([])
    }
  }
  let dist = Array::make(n_atoms, 1000000)
  let prev_node = Array::make(n_atoms, -1)
  let prev_edge = Array::make(n_atoms, -1)
  let used = Array::make(n_atoms, false)
  dist[src_i] = 0
  for _step = 0; _step < n_atoms; _step = _step + 1 {
    let mut u = -1
    let mut best = 1000000
    for i = 0; i < n_atoms; i = i + 1 {
      if !used[i] && dist[i] < best {
        best = dist[i]
        u = i
      }
    }
    if u == -1 {
      break
    }
    used[u] = true
    for ei = 0; ei < self.edges.length(); ei = ei + 1 {
      let e = self.edges[ei]
      if atom_idx(e.src) == u {
        let v = atom_idx(e.dst)
        let nd = dist[u] + e.cost
        if nd < dist[v] {
          dist[v] = nd
          prev_node[v] = u
          prev_edge[v] = ei
        }
      }
    }
  }
  let mut best_t = -1
  let mut best_cost = 1000000
  for t in targets {
    let ti = atom_idx(t)
    if dist[ti] < best_cost {
      best_cost = dist[ti]
      best_t = ti
    }
  }
  if best_t == -1 {
    return None
  }
  let rev : Array[BridgeEdge] = []
  let mut cur = best_t
  while cur != src_i && cur != -1 {
    let ei = prev_edge[cur]
    if ei < 0 {
      return None
    }
    rev.push(self.edges[ei])
    cur = prev_node[cur]
  }
  let path : Array[BridgeEdge] = Array(capacity=rev.length())
  for i = rev.length() - 1; i >= 0; i = i - 1 {
    path.push(rev[i])
  }
  Some(path)
}

///|
/// Entry recorded on a `BridgeStack` to invert dual multipliers back to original constraints.
#derive(Eq, Debug)
pub(all) struct DualMapEntry {
  orig_constraint : Int32
  bridged_constraint : Int32
  scale : Double
}

///|
/// LIFO dual/Farkas reverse-mapping stack maintained across constraint bridges.
#derive(Debug)
pub struct BridgeStack {
  entries : Array[DualMapEntry]
}

///|
/// Create an empty `BridgeStack`.
pub fn BridgeStack::new() -> BridgeStack {
  { entries: [], }
}

///|
/// Record a linear dual multiplier mapping `y_orig += scale * y_bridged`.
pub fn BridgeStack::push(
  self : BridgeStack,
  orig_constraint : Int32,
  bridged_constraint : Int32,
  scale~ : Double = 1.0,
) -> Unit {
  self.entries.push({ orig_constraint, bridged_constraint, scale, })
}

///|
/// Map dual multipliers from bridged constraints back onto the original constraint space.
pub fn BridgeStack::map_duals(
  self : BridgeStack,
  n_orig : Int32,
  bridged_duals : ArrayView[Double],
) -> Array[Double] {
  let out = Array::make(n_orig, 0.0)
  for i = self.entries.length() - 1; i >= 0; i = i - 1 {
    let e = self.entries[i]
    if e.orig_constraint >= 0 &&
      e.orig_constraint < n_orig &&
      e.bridged_constraint >= 0 &&
      e.bridged_constraint < bridged_duals.length() {
      out[e.orig_constraint] += e.scale * bridged_duals[e.bridged_constraint]
    }
  }
  out
}
