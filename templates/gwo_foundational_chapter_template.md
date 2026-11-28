<!--
TEMPLATE: Foundational Algorithm Description (Book Chapter / Methodology Section)
EXTRACTED FROM: Rezaei, Bozorg-Haddad, & Chu (2018), "Chapter 9: Grey Wolf Optimization (GWO) Algorithm", Studies in Computational Intelligence 720.
USAGE: Use as a clean structural scaffold for describing the biological inspiration, mathematical model, optimization flow, and pseudocode of a GWO variant.
-->

# {{CHAPTER_OR_SECTION_TITLE}}: {{ALGORITHM_NAME}} ({{ACRONYM}})

**Authors:** {{AUTHORS_LIST}}

## Abstract
{{ABSTRACT_TEXT}}

---

## 1. Introduction
{{INTRO_LITERATURE_AND_APPLICATIONS}}

---

## 2. Biological / Natural Process of {{ACRONYM}}
1. **Social Hierarchy:** Roles of $\alpha$ (leader), $\beta$ (advisor/disciplinarian), $\delta$ (subordinates: scouts, sentinels, elders, hunters, caretakers), and $\omega$ (followers).
2. **Group Hunting Phases:**
   - Tracking, chasing, and approaching the prey.
   - Pursuing, encircling, and harassing the prey until it stops moving.
   - Attacking the prey.

---

## 3. Mathematical Model of {{ACRONYM}}

### 3.1. Social Hierarchy
{{SOCIAL_HIERARCHY_MODEL}}

### 3.2. Encircling the Prey
{{ENCIRCLING_EQUATIONS}}

### 3.3. Hunting Behavior
{{HUNTING_EQUATIONS}}

### 3.4. Attacking the Prey (Exploitation)
{{ATTACKING_MODEL}} <!-- Condition |A| < 1 and parameter schedule. -->

### 3.5. Searching for the Prey (Exploration)
{{SEARCHING_MODEL}} <!-- Condition |A| > 1 and stochastic weight C. -->

### Table 1: Algorithm Characteristics Mapping
| General Algorithm Element | {{ACRONYM}} Equivalent |
| :--- | :--- |
| Decision variable | {{VAR_MAPPING}} |
| Solution | {{SOL_MAPPING}} |
| Best solution | {{BEST_MAPPING}} |
| Fitness function | {{FITNESS_MAPPING}} |
| Selection | {{SELECTION_MAPPING}} |
| New solution generation | {{OPERATOR_MAPPING}} |

---

## 4. Optimization Process in {{ACRONYM}}

1. {{STEP_1_INIT}}
2. {{STEP_2_FITNESS}}
3. {{STEP_3_LEADERS}}
4. {{STEP_4_UPDATE}}
5. {{STEP_5_EXPLORE_EXPLOIT_BALANCE}}
6. {{STEP_6_TERMINATION}}

*(Include Flowchart diagram reference here.)*

---

## 5. Pseudocode of {{ACRONYM}}

```text
Begin
  Initialize population X_i (i = 1, 2, ..., n)
  Initialize control parameters {{CONTROL_PARAMS}}
  Calculate fitness values and rank (X_alpha, X_beta, X_delta)
  t = 0
  While (t < MaxIter / NFE < MaxNFE)
    For each search agent
      Update position using {{ACRONYM}} equations
    End for
    Update control parameters
    Evaluate fitness of all agents and update X_alpha, X_beta, X_delta
    t = t + 1
  End while
End
```

---

## 6. Conclusions
{{CONCLUSIONS_TEXT}}

---

## References
See [REFERENCES.md](../REFERENCES.md).
