# IsoSourceR

A lightweight, transparent implementation of IsoSource-style mixing models in R for estimating feasible source contributions from multi-tracer data.

---

## Overview

IsoSourceR provides a generic, deterministic mixing model for estimating source contributions to environmental mixtures using tracer data (e.g., stable isotopes, geochemical indicators).

The model follows a constraint-based approach:
- Source fractions are iterated at a fixed increment (e.g., 1%)
- Mass-balance relationships are enforced across one or more tracers
- Feasible solutions are retained within user-defined tolerances

Rather than producing a single solution, IsoSourceR characterizes the **full feasible solution space**, allowing interpretation of dominant source tendencies while explicitly acknowledging non-uniqueness.

---

## Key Features

- Supports **any number of sources** and **any tracers**
- Works with **multi-tracer systems** (e.g., δ¹⁸O, δ²H, EC, etc.)
- Flexible **tolerance thresholds**
- Optional **fallback to reduced tracer sets**
- Returns:
  - All feasible source combinations
  - Summary statistics (mean, min, max, standard deviation, quantiles)
- Fully **generic** and not tied to a specific application domain

---

## Method Description

For a given mixture sample, tracer values are represented as:

\[
\delta_{mix,j} = \sum_{i=1}^{n} f_i \delta_{i,j}
\]

subject to:

\[
\sum_{i=1}^{n} f_i = 1, \quad 0 \le f_i \le 1
\]

where:
- \( \delta_{mix,j} \) is the value of tracer \( j \) in the mixture
- \( \delta_{i,j} \) is the value of tracer \( j \) in source \( i \)
- \( f_i \) is the fractional contribution of source \( i \)

The model enumerates all possible combinations of \( f_i \) at a fixed increment and retains those that satisfy:

\[
|\delta_{pred} - \delta_{obs}| \le \text{tolerance}
\]

for all tracers.

---

## Conceptual Framework

IsoSourceR is designed for **underdetermined mixing systems**, where multiple combinations of source contributions are consistent with observed tracer values.

Unlike traditional regression-based or Bayesian approaches:
- No single "best" solution is imposed
- No prior distributions are required
- The full set of feasible solutions is preserved

This makes the approach particularly useful for:
- diagnostic analysis
- exploratory studies
- systems with overlapping source signatures

---

## Comparison to Other Approaches

| Approach        | Output                        | Assumptions                  |
|----------------|------------------------------|------------------------------|
| IsoSourceR     | Feasible solution space      | Minimal assumptions          |
| Frequentist    | Single estimate + CI         | Error model required         |
| Bayesian       | Posterior distributions      | Requires priors + likelihood |

---

## Installation

Clone the repository:

```bash
git clone https://github.com/yourusername/IsoSourceR.git
