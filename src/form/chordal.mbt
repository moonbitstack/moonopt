// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Clique-tree decomposition of a sparse symmetric sparsity graph for SDP splitting.
#derive(Debug)
pub(all) struct CliqueTree {
  n : Int32
  cliques : Array[Array[Int32]]
  edges : Array[(Int32, Int32, Array[Int32])]
  max_clique_size : Int32
}

///|
fn has_edge(adj : Array[Array[Int32]], u : Int32, v : Int32) -> Bool {
  for w in adj[u] {
    if w == v {
      return true
    }
  }
  false
}

///|
fn add_undirected(adj : Array[Array[Int32]], u : Int32, v : Int32) -> Unit {
  if u == v || has_edge(adj, u, v) {
    return
  }
  adj[u].push(v)
  adj[v].push(u)
}

///|
fn intersection(a : Array[Int32], b : Array[Int32]) -> Array[Int32] {
  let out : Array[Int32] = []
  for x in a {
    for y in b {
      if x == y {
        out.push(x)
        break
      }
    }
  }
  out
}

///|
fn is_subset(sub : Array[Int32], sup : Array[Int32]) -> Bool {
  for x in sub {
    let mut found = false
    for y in sup {
      if x == y {
        found = true
        break
      }
    }
    if !found {
      return false
    }
  }
  true
}

///|
/// Compute a chordal extension and maximum-weight spanning clique tree via MCS ordering.
pub fn chordal_decompose(
  n : Int32,
  edges : Array[(Int32, Int32)],
) -> CliqueTree {
  if n <= 0 {
    return { n: 0, cliques: [], edges: [], max_clique_size: 0, }
  }
  let adj : Array[Array[Int32]] = Array::makei(n, fn(_) { [] })
  for e in edges {
    if e.0 >= 0 && e.0 < n && e.1 >= 0 && e.1 < n && e.0 != e.1 {
      add_undirected(adj, e.0, e.1)
    }
  }
  // Maximum Cardinality Search (MCS) ordering (reverse elimination order).
  let numbered = Array::make(n, false)
  let weight = Array::make(n, 0)
  let order = Array::make(n, 0)
  for pos = n - 1; pos >= 0; pos = pos - 1 {
    let mut best = -1
    let mut best_w = -1
    for v = 0; v < n; v = v + 1 {
      if !numbered[v] && weight[v] > best_w {
        best_w = weight[v]
        best = v
      }
    }
    numbered[best] = true
    order[pos] = best
    for w in adj[best] {
      if !numbered[w] {
        weight[w] += 1
      }
    }
  }
  let rank = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    rank[order[i]] = i
  }
  // Chordal fill-in in elimination order.
  for idx = 0; idx < n; idx = idx + 1 {
    let v = order[idx]
    let higher : Array[Int32] = []
    for w in adj[v] {
      if rank[w] > idx {
        higher.push(w)
      }
    }
    for i = 0; i < higher.length(); i = i + 1 {
      for j = i + 1; j < higher.length(); j = j + 1 {
        add_undirected(adj, higher[i], higher[j])
      }
    }
  }
  // Extract candidate cliques and retain maximal ones.
  let raw_cliques : Array[Array[Int32]] = []
  for idx = 0; idx < n; idx = idx + 1 {
    let v = order[idx]
    let c : Array[Int32] = [v]
    for w in adj[v] {
      if rank[w] > idx {
        c.push(w)
      }
    }
    c.sort()
    raw_cliques.push(c)
  }
  let cliques : Array[Array[Int32]] = []
  for i = 0; i < raw_cliques.length(); i = i + 1 {
    let ci = raw_cliques[i]
    let mut dominated = false
    for j = 0; j < raw_cliques.length(); j = j + 1 {
      if i == j {
        continue
      }
      let cj = raw_cliques[j]
      if cj.length() > ci.length() && is_subset(ci, cj) {
        dominated = true
        break
      }
      if cj.length() == ci.length() && j < i && is_subset(ci, cj) {
        dominated = true
        break
      }
    }
    if !dominated {
      cliques.push(ci)
    }
  }
  let mut max_clique_size = 0
  for c in cliques {
    if c.length() > max_clique_size {
      max_clique_size = c.length()
    }
  }
  // Maximum-weight spanning tree over clique intersection graph (Prim's algorithm).
  let nc = cliques.length()
  let tree_edges : Array[(Int32, Int32, Array[Int32])] = []
  if nc >= 2 {
    let in_tree = Array::make(nc, false)
    in_tree[0] = true
    for _step = 1; _step < nc; _step = _step + 1 {
      let mut best_u = -1
      let mut best_v = -1
      let mut best_sep : Array[Int32] = []
      let mut best_w = -1
      for u = 0; u < nc; u = u + 1 {
        if !in_tree[u] {
          continue
        }
        for v = 0; v < nc; v = v + 1 {
          if in_tree[v] {
            continue
          }
          let sep = intersection(cliques[u], cliques[v])
          if sep.length() > best_w {
            best_w = sep.length()
            best_u = u
            best_v = v
            best_sep = sep
          }
        }
      }
      if best_v == -1 {
        break
      }
      in_tree[best_v] = true
      tree_edges.push((best_u, best_v, best_sep))
    }
  }
  { n, cliques, edges: tree_edges, max_clique_size, }
}
