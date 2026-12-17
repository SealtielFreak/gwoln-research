# Narrative arc: emphasis on the proposal

The sketch in `assets/narrative-arc.jpg` shows how the paper is read. The horizontal axis is the reading order, from the abstract to the conclusion. The vertical axis is the emphasis placed on the proposal. The blue curve is the target shape. The purple and green vertical lines split the paper into zones A, B, C and D.

## Contents

- Zones
- Emphasis scale
- Ceiling rule
- Required dips
- Reading order and writing order
- How to audit a draft
- Relation to the prose pass
- Common failure modes

## Zones

| Zone | Content | Target emphasis | What the reader should get |
| --- | --- | --- | --- |
| A | Title, abstract, introduction, contributions | 4 to 5, descending towards B | What is proposed, which weaknesses it targets, and what was demonstrated |
| B | Base algorithm, its weaknesses with support, close variants and alternatives | 1 to 2 | A fair, neutral picture of the state of the art that ends with the gap |
| Pivot (green line) | Table of differences against the base algorithm | 1 to 2, lowest point | Exactly what changes, component by component |
| B to C | Mechanisms, pseudocode, complexity, experimental design | rises from 1 to 2; design stays at 1 | How the proposal works and how it will be tested, without selling |
| C | Final comparisons: metrics, tables, ECDF, tests, ablation | 3, with dips | Quantified evidence, including ties and losses |
| D | Discussion, threats to validity, conclusions | 4 to 5 | What the evidence means for each weakness, within its scope |

## Emphasis scale

Emphasis is defined by how much of the text has the proposal as its subject and by the strength of the verbs used about it.

| Level | Use | Typical verbs and forms | Allowed claim status |
| --- | --- | --- | --- |
| 1 | Neutral description | "is defined as", "uses", "updates", "is evaluated on" | none needed |
| 2 | Technical contrast | "unlike LSHADE, the proposal ...", "replaces", "adds" | none needed (factual design statements) |
| 3 | Quantified result | "obtains a lower median error on k of n functions (test, alpha, A12)" | demonstrated |
| 4 | Interpretation | "we attribute this to", "is consistent with", "suggests" | demonstrated or suggested, labeled as such |
| 5 | Thesis and contribution | "improves", "reduces", "solves W_i within scope S" | demonstrated only |

Adjectives of superiority ("novel", "efficient", "powerful", "clearly superior") never raise the level. Replace them with a level 3 sentence.

## Ceiling rule

- The emphasis of a paragraph may not exceed the strongest status of the claims it uses: a paragraph that relies on a suggested claim stays at level 4 at most, and a pending claim is not stated at all.
- Zone D may be the highest point of the curve only as focus: it gathers demonstrated claims and relates them to the weaknesses. It never introduces a new claim, a new magnitude, or a wider scope than Section 5 supports.
- Zone A may announce only claims that are demonstrated in zone C.

## Required dips

- **Zone B.** Crediting the base algorithm and the alternatives in a neutral tone is what makes the later comparison credible. A reviewer asks how the proposal differs from the closest variants; zone B answers before they ask.
- **Pivot.** The lowest point. It is the most technical part of the paper and it sells nothing.
- **Experimental design.** Stays at level 1, so it does not read as chosen in favor of the proposal.
- **Zone C.** The curve wobbles. Each dip is a place where the proposal ties or loses, or where an ablation shows a mechanism contributes little. Hiding these dips is the most common reason for a reject.
- **Zone D.** Threats to validity and limitations form a short dip before the final rise, so they are never skipped.

## Reading order and writing order

The arc describes reading. Writing follows the evidence:

1. Experimental design (frozen at Gate 2).
2. Zone C results, from generated tables and figures.
3. Zone B, the pivot table and the method.
4. Discussion, threats and conclusions (zone D).
5. Introduction (zone A).
6. Title and abstract.

## How to audit a draft

1. Split the draft into paragraphs and assign each one its zone.
2. Rate each paragraph from 1 to 5 with the scale above.
3. For every paragraph rated 3 or higher, list the claim IDs it relies on and check their status in the claims register.
4. Flag every paragraph whose level exceeds the allowed level for its zone or for its claims.
5. Plot or tabulate the levels in reading order and compare with the target curve. Missing dips in B, the pivot, C or D are findings.

The adversarial reviewer runs this audit at Gate 6 and reports the flagged paragraphs with the level found, the level allowed, and the fix.

## Relation to the prose pass

The sepia skill used at Gate 4 (prose-pass.md) reports, from its own sources, that model prose is most identifiable in the long middle of a text and that emphasis spread evenly is a model habit while human emphasis clusters where it matters. The arc asks for the same thing. The arc decides where emphasis goes and how high; the prose pass only removes filler around it and never raises a level.

## Common failure modes

- Zone A promises more than zone C shows.
- Zone B criticizes the base algorithm without support, so that the proposal looks better.
- The method section argues instead of describing.
- The design section justifies choices by the results they produced.
- Zone C reports only the functions where the proposal wins.
- The conclusion introduces a magnitude or a generalization that never appears in the results.
