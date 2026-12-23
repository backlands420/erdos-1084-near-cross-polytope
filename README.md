# Erdős #1084: contact numbers just above the cross-polytope

f_d(n) is the largest number of pairs at distance exactly 1 among n points of R^d with all distances at least 1.

Written proofs in [PROOF.md](PROOF.md):

- f_d(2d+1) = d(2d-1) for every d >= 3, with a unique extremal set for d >= 4 (cross-polytope plus one point over a facet).
- f_d(2d+2) = 2d^2 for every d >= 4, except f_d(2d+2) = 2d^2 + 1 when d = 4m(m+1), that is d = 8, 24, 48, 80, ...

What this is not: it does not touch the main question of Problem 1084, the growth of f_d(n) for fixed d as n → ∞. It is a finite range, n close to 2d.

Earlier work:

- The values for n <= 2d (up to f_d(2d) = 2d(d-1)) are in the working report https://erdosproblemaday.com/report/1084 (July 2026). f_3(7) = 15 was known.
- https://github.com/Foundation-0/incentre-lattices/pull/134 (December 2026) bounds f_d(n) for large n in d = 3, 4, 8, 24. At n = 2d+1 and 2d+2 in those dimensions its upper bounds are weaker than the trivial C(n,2).
- Ziyu Neroli, "Contact numbers of congruent balls in high dimensions" (December 2026), treats growing d with n much larger than d^(3/2).

We found no earlier statement of the two results above (except d = 3, n = 7) in GitHub, arXiv, Zenodo, erdosproblemaday.com or web searches (23 December 2026). That is a search miss, not proof of novelty.

Files:

- `check_constructions.py`: exact check, in Q(√(d+1)), of the constructions for 3 <= d < 130.
- `search.py d n seconds seed`: random numerical search for better point sets; needs numpy and scipy. For (d,n) = (3,7), (3,8), (4,9), (4,10), (5,11), (5,12) it reached the stated maximum and never exceeded it (15, 18, 28, 32, 45, 50 contacts; (3,8) is not proved here). This is evidence, not part of the proof.

Made with AI: Claude (Anthropic) chose the question, wrote the proof, the code and the text. A separate Claude agent, given only the proof, checked every step and found no error; its small wording and detail repairs were then made. No human has checked the mathematics, and there is no Lean proof.

Author handle: backlands420.
