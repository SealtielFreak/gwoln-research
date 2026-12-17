# Venues and policies

Policies change. This table was compiled in December 2026 from publisher pages and secondary sources. Before submission, open the current author guidelines of the target venue and update the row. Cells marked "not verified" must not be presented as requirements.

## Contents

- Venue table
- Generative AI declarations
- Novelty and metaphor policies
- Reproducibility
- Venue checklist

## Venue table

| Venue | Publisher | Generative AI declaration | Novelty and metaphor policy | Reproducibility |
| --- | --- | --- | --- | --- |
| ACM TELO | ACM | Use allowed and fully disclosed (for example in the acknowledgements); check the ACM authorship policy updated in 2026 | Discourages new metaphor-based methods; asks for an explanation of why the algorithm could not be described as a variant of an established one in standard terminology | Strongly encourages code and data; reproducibility badges |
| GECCO | ACM | As ACM | not verified | not verified |
| IEEE Transactions on Evolutionary Computation, IEEE CEC | IEEE | In the acknowledgements: system used, sections affected, level of use | no explicit editorial statement found | not verified |
| Swarm and Evolutionary Computation, Applied Soft Computing, Information Sciences | Elsevier | Dedicated section before the references; authors verify references themselves | no explicit editorial policy found; Swarm and Evolutionary Computation has published methodological guidelines against metaphor-based design | not verified |
| Swarm Intelligence, Journal of Heuristics | Springer Nature | Documented in the methods section; copy editing assisted by AI may not need a declaration | Both journals are cited as having restrictive policies on metaphor-based metaheuristics | not verified |
| Evolutionary Computation (MIT Press), PPSN | various | not verified | not verified | not verified |

No publisher accepts an AI system as an author.

A prose pass with sepia or any other editing tool does not remove the need for the declaration; when the publisher asks which tasks were assisted, list AI-assisted editing among them.

## Generative AI declarations

Draft the declaration with the user, stating only what actually happened. Templates to adapt (the wording is a starting point, not the publisher's official text):

- **Elsevier.** A section titled as the publisher requires (check the current title), placed before the references: "During the preparation of this work the authors used [tool] in order to [purpose, sections]. After using this tool, the authors reviewed and edited the content as needed, verified all references, and take full responsibility for the content of the publication."
- **IEEE.** In the acknowledgements: "The authors used [tool] to [purpose] in [sections]. All content, data, and references were verified by the authors."
- **Springer Nature.** In the methods section, describe how the tool was used, for which tasks and how outputs were checked.
- **ACM.** Full disclosure of the tool and its use, in the place the venue requires (usually the acknowledgements).

## Novelty and metaphor policies

- The 2022 open letter by Aranha et al. (Swarm Intelligence 16:1-6) asks journals not to publish new metaphor-based methods unless authors: present the method in standard optimization terminology; show that it brings useful new concepts; justify the metaphor scientifically; and compare fairly with the state of the art using current benchmarking practice.
- Treat these four conditions as the default bar for any venue, regardless of its written policy.

## Reproducibility

- Default for every venue: public repository with code, configurations, seeds, raw results and a regeneration command; tagged version cited in the paper.

## Venue checklist

- [ ] Current author guidelines read on [date]; this file updated.
- [ ] Length, template and section structure.
- [ ] Anonymization requirements for review.
- [ ] Generative AI declaration in the required place and format.
- [ ] Code and data availability statement.
- [ ] Reference style.
- [ ] Supplementary material limits.
