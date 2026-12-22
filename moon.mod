name = "moonbitstack/moonopt"

version = "0.2.2"

readme = "README.md"

repository = "https://github.com/moonbitstack/moonopt"

license = "Apache-2.0"

keywords = [
  "optimization",
  "linear-programming",
  "quadratic-programming",
  "milp",
  "conic",
  "simplex",
  "interior-point",
  "pdhg",
  "admm",
  "sdp",
  "nlp",
  "cp-sat",
  "minlp",
  "bayesian-optimization",
  "cma-es",
  "hpo",
]

description = "Mathematical optimization, conic/IPM/ADMM/SDP/NLP/MIP/CP solvers, KKT differentiation, and Ask-Tell multi-fidelity HPO for MoonBit."

source = "src"

import {
  "moonbitstack/moonvec@0.2.5",
  "moonbitstack/moonnum@0.4.3",
  "moonbitstack/moonmath@0.4.2",
  "moonbitstack/moonstl@0.6.1",
  "moonbitstack/moonrand@0.2.3",
  "moonbitstack/moonknob@0.3.1",
  "moonbitstack/moondask@0.1.6",
  "moonbitstack/moonast@0.3.3",
  "moonbitstack/moonsmt@0.1.5",
  "moonbitstack/moongraph@0.3.6",
  "moonbitstack/moonzip@0.6.0",
  "moonbitstack/mooncli@0.1.2",
  "moonbitstack/moonsym@0.1.5",
  "moonbitstack/moontile@0.1.5",
}
