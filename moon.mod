name = "moonbitstack/moonopt"

version = "0.3.1"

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
  "moonbitstack/moonvec@0.3.0",
  "moonbitstack/moonnum@0.7.0",
  "moonbitstack/moonmath@0.6.0",
  "moonbitstack/moonstl@0.8.0",
  "moonbitstack/moonrand@0.5.0",
  "moonbitstack/moonknob@0.5.0",
  "moonbitstack/moondask@0.2.0",
  "moonbitstack/moonast@0.6.0",
  "moonbitstack/moonjson@0.8.0",
  "moonbitstack/moonsmt@0.2.0",
  "moonbitstack/moongraph@0.5.0",
  "moonbitstack/moonzip@0.9.0",
  "moonbitstack/mooncli@0.4.0",
  "moonbitstack/moonsym@0.2.0",
  "moonbitstack/moontile@0.2.0",
  "moonbitstack/moonward@0.5.0",
}
