name = "moonbitstack/moonopt"

version = "0.2.3"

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
  "moonbitstack/moonvec@0.2.6",
  "moonbitstack/moonnum@0.5.0",
  "moonbitstack/moonmath@0.5.0",
  "moonbitstack/moonstl@0.7.1",
  "moonbitstack/moonrand@0.3.1",
  "moonbitstack/moonknob@0.4.0",
  "moonbitstack/moondask@0.1.7",
  "moonbitstack/moonast@0.4.0",
  "moonbitstack/moonsmt@0.1.6",
  "moonbitstack/moongraph@0.4.1",
  "moonbitstack/moonzip@0.7.1",
  "moonbitstack/mooncli@0.2.1",
  "moonbitstack/moonsym@0.1.6",
  "moonbitstack/moontile@0.1.6",
}
