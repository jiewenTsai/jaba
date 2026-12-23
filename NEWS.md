# jaba 0.10.0

- The package is renamed from jaba.cond to jaba. Load it with `library(jaba)`. The functions and the classes
  keep their names (`cond_model()`, `cond_gibbs()`, `cond_ecm()`, class `jaba_cond`). Messages start with
  `jaba:`, and the options are `jaba.memory_limit_gb`, `jaba.rng` and `jaba.collapse_da` (they were
  `jaba.cond.memory_limit_gb`, ...).
- The version jumps from 0.4.0 to 0.10.0. The package that was called jaba (the RTMB engine, last version
  0.9.3) is now jaba.rtmb, and a requirement such as `jaba (>= 0.10.0)` has to tell the two apart.
- `cond_mermaid()`, `cond_dot()` and `plot()` draw a model as Mermaid text, Graphviz DOT text or a base R plot.
