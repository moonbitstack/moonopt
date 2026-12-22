// Copyright 2026 Leo Cheng
// SPDX-License-Identifier: Apache-2.0

///|
/// Directed capacitated arc in a minimum-cost network flow problem.
#derive(Eq, Debug)
pub(all) struct NetworkArc {
  from : Int32
  to : Int32
  cap : Double
  cost : Double
}

///|
/// Minimum-cost flow specification (`supply[i] > 0` source, `< 0` sink).
#derive(Debug)
pub(all) struct NetworkProblem {
  num_nodes : Int32
  supply : Array[Double]
  arcs : Array[NetworkArc]
}

///|
/// Solution of a minimum-cost network flow problem.
#derive(Debug)
pub(all) struct NetworkResult {
  status : @spec.OptStatus
  cost : Double
  flows : Array[Double]
}

///|
priv struct ResEdge {
  to : Int32
  rev : Int32
  mut cap : Double
  cost : Double
  orig_idx : Int32
  is_fwd : Bool
}

///|
/// Solve a capacitated minimum-cost flow problem via successive shortest augmenting paths
/// with Bellman-Ford/Johnson dual node potentials.
pub fn solve_min_cost_flow(prob : NetworkProblem) -> NetworkResult {
  let n = prob.num_nodes
  let m = prob.arcs.length()
  if n <= 0 || prob.supply.length() != n {
    return { status: @spec.OptStatus::Infeasible, cost: 0.0, flows: [], }
  }
  let mut balance = 0.0
  for s in prob.supply {
    balance += s
  }
  if balance.abs() > 1.0e-7 {
    return { status: @spec.OptStatus::Infeasible, cost: 0.0, flows: [], }
  }
  // Super-source `n`, super-sink `n + 1`
  let s_node = n
  let t_node = n + 1
  let total_n = n + 2
  let graph : Array[Array[ResEdge]] = Array::makei(total_n, fn(_) { [] })
  let add_edge = fn(
    u : Int32,
    v : Int32,
    cap : Double,
    cost : Double,
    orig_idx : Int32,
  ) {
    let fwd_idx = graph[u].length()
    let rev_idx = graph[v].length()
    graph[u].push({ to: v, rev: rev_idx, cap, cost, orig_idx, is_fwd: true, })
    graph[v].push({
      to: u,
      rev: fwd_idx,
      cap: 0.0,
      cost: -cost,
      orig_idx,
      is_fwd: false,
    })
  }
  for i = 0; i < m; i = i + 1 {
    let a = prob.arcs[i]
    if a.from >= 0 && a.from < n && a.to >= 0 && a.to < n && a.cap >= 0.0 {
      add_edge(a.from, a.to, a.cap, a.cost, i)
    }
  }
  let mut need = 0.0
  for i = 0; i < n; i = i + 1 {
    if prob.supply[i] > 1.0e-12 {
      add_edge(s_node, i, prob.supply[i], 0.0, -1)
      need += prob.supply[i]
    } else if prob.supply[i] < -1.0e-12 {
      add_edge(i, t_node, -prob.supply[i], 0.0, -1)
    }
  }
  let pot = Array::make(total_n, 0.0)
  // Initial Bellman-Ford potentials to support negative arc costs cleanly.
  let inf = 1.0e300
  let dist = Array::make(total_n, inf)
  dist[s_node] = 0.0
  for _it = 0; _it < total_n; _it = _it + 1 {
    let mut updated = false
    for u = 0; u < total_n; u = u + 1 {
      if dist[u] >= inf * 0.5 {
        continue
      }
      for e in graph[u] {
        if e.cap > 1.0e-12 && dist[u] + e.cost < dist[e.to] - 1.0e-12 {
          dist[e.to] = dist[u] + e.cost
          updated = true
        }
      }
    }
    if !updated {
      break
    }
  }
  for i = 0; i < total_n; i = i + 1 {
    if dist[i] < inf * 0.5 {
      pot[i] = dist[i]
    }
  }
  let mut pushed = 0.0
  let mut total_cost = 0.0
  let prev_node = Array::make(total_n, -1)
  let prev_edge = Array::make(total_n, -1)
  let used = Array::make(total_n, false)
  while pushed < need - 1.0e-9 {
    for i = 0; i < total_n; i = i + 1 {
      dist[i] = inf
      prev_node[i] = -1
      prev_edge[i] = -1
      used[i] = false
    }
    dist[s_node] = 0.0
    for _step = 0; _step < total_n; _step = _step + 1 {
      let mut u = -1
      let mut best = inf
      for i = 0; i < total_n; i = i + 1 {
        if !used[i] && dist[i] < best {
          best = dist[i]
          u = i
        }
      }
      if u == -1 {
        break
      }
      used[u] = true
      for ei = 0; ei < graph[u].length(); ei = ei + 1 {
        let e = graph[u][ei]
        if e.cap > 1.0e-12 {
          let nd = dist[u] + e.cost + pot[u] - pot[e.to]
          if nd < dist[e.to] - 1.0e-12 {
            dist[e.to] = nd
            prev_node[e.to] = u
            prev_edge[e.to] = ei
          }
        }
      }
    }
    if dist[t_node] >= inf * 0.5 {
      break
    }
    for i = 0; i < total_n; i = i + 1 {
      if dist[i] < inf * 0.5 {
        pot[i] += dist[i]
      }
    }
    let mut aug = need - pushed
    let mut cur = t_node
    while cur != s_node {
      let pu = prev_node[cur]
      let ei = prev_edge[cur]
      let c = graph[pu][ei].cap
      if c < aug {
        aug = c
      }
      cur = pu
    }
    cur = t_node
    while cur != s_node {
      let pu = prev_node[cur]
      let ei = prev_edge[cur]
      let rev = graph[pu][ei].rev
      graph[pu][ei].cap -= aug
      graph[cur][rev].cap += aug
      total_cost += aug * graph[pu][ei].cost
      cur = pu
    }
    pushed += aug
  }
  if (need - pushed).abs() > 1.0e-7 {
    return {
      status: @spec.OptStatus::Infeasible,
      cost: 0.0,
      flows: Array::make(m, 0.0),
    }
  }
  let flows = Array::make(m, 0.0)
  for u = 0; u < n; u = u + 1 {
    for e in graph[u] {
      if e.is_fwd && e.orig_idx >= 0 {
        flows[e.orig_idx] = prob.arcs[e.orig_idx].cap - e.cap
      }
    }
  }
  { status: @spec.OptStatus::Optimal, cost: total_cost, flows, }
}
