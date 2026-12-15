# Sharp rank thresholds for trace quotients of Reed–Solomon stabilizer constructions

Preprint • Bryan Sanchez • 14 December 2026

[Manuscript](trace-quotients.pdf) · [TeX source](trace-quotients.tex) · [Replay program](verify.py) · [Expected output](expected.txt) · [Distance check](check_distance.py)

The paper studies binary stabilizer checks obtained by evaluating all polynomials of degree less than r over GF(2^m), for odd m ≥ 5, and quotienting each symbol by the radical of a rank-(m−1) alternating form. At length 2^m − o with o = 1 or 2 and a single common Frobenius exponent, it proves that commuting checks have full binary rank mr up to a threshold on r that is sharp (attained by the square twist), and it characterizes the first rank loss for the square twist. Quartic constructions over GF(32) give pure `[[n, n−12, 6]]_4` codes at n = 30, 31, 32, and a local endomorphism calculation shows the three images are not linear over a larger field, even after invertible binary changes at each site.

## Proof status and evidence

| Assertion | Evidence and scope |
|---|---|
| Rank thresholds for a single twist | Written proofs in the manuscript. At length 2^m − o with o = 1 or 2, full rank mr holds for 2 ≤ r ≤ 8 − o and is sharp for each odd m ≥ 7. |
| First rank loss | The eight-point polynomial criterion for the square twist and the construction from three-dimensional subspaces with vanishing inverse sum are proved on paper. The point count uses the cited affine Weil bound. |
| Two twists | Rank mr − 1 after deleting an affine flat, under an explicit degree bound. Proved on paper. |
| Finite examples | The replay program recomputes the examples with exact integer arithmetic: field arithmetic from the moduli, full nonzero cycles, ranks, supports, moment sums, Pfaffian parity and local endomorphism equations. |
| Larger degrees (9, 11, 13) | The program checks local maps, moment sums and logical trace conditions. The ranks follow from the polynomial kernel lemma in the paper. |
| Distance of the three quartic codes | The proof is on paper (interpolation). `check_distance.py` rechecks it separately: it reads the generator rows that `verify.py` constructs (it is independent of the interpolation proof, not of the construction), confirms they give a nondegenerate alternating form at each site and that the 24 independent generators commute, and exhaustively checks every set of five sites (142,506, 169,911 and 201,376 sets) for a nonzero dual word. There is none, so the three codes are pure with distance at least 6. It also finds a weight-6 dual word on a support with no nonzero stabilizer. |
| Scope | Not formalized in a proof assistant. No numerical solvers and no floating point. No exhaustive code search. No claim of priority. The paper proves no distance upper bound of its own, so that distance 6 is optimal for these additive codes rests on the cited online table. Prior ingredients are credited in the manuscript. |

On 14 December 2026 the CodeTables page for ququart quantum codes listed lower bound 5 and upper bound 6 for the three parameter sets [[30,18]]_4, [[31,19]]_4 and [[32,20]]_4. The constructed codes have distance 6. The paper makes no claim of priority, because a table can lag the literature.

A successful replay checks the finite computations. It cannot establish the general proofs or priority.

## Replay

From this directory run the following command with Python 3.10 or later (it uses int.bit_count). It was tested with CPython 3.12, 3.13 and 3.14. The program uses assertions, rejects optimized execution, and reads no reference output or external data. All arithmetic uses integers.

```sh
python3 -I -B verify.py
```

A successful run exits zero and prints exactly the contents of `expected.txt`. The separate check `python3 -I -B check_distance.py` takes about ten seconds.

### Reading the output

Bit i encodes the coefficient of u to the power i. The modulus integers use the same convention, including the leading term.

| Binary degree | Modulus | Reconstructed lengths |
|---|---|---|
| 5 | 37 | 30, 31, 32 |
| 7 | 131 | 126, 127 |
| 9 | 529 | 510 |
| 11 | 2053 | 2046, 2047 |
| 13 | 8219 | 8190, 8191 |

The power cycle of u must reach every nonzero element. At degree five the program checks all local coefficient pairs, the shifted Pfaffian and all separable octic candidates of the indicated form. It also solves the binary commutation equations on the common quotient and checks the quadratic Pfaffian sum on a basis of solutions and all pairwise sums. For each of the three quartic images it solves the equations for all binary block-diagonal endomorphisms. At degrees five and seven it checks the moments, builds binary rows, computes the Gram pairing and ranks, and represents the logical functionals by labels. The cut is the rank of the original row space projected to the displayed support. Each length-127 extra check is a list of nonzero site and field-representative pairs; missing sites have zero label. The verifier constructs these checks as binary dependencies, then tests the enlarged space.

At degrees nine through thirteen it verifies the active local maps, moment sums and explicit logical trace conditions. The universal obstruction, absence of smaller dual supports, parity, endomorphisms and point count have written proofs. The replay does not enumerate all stabilizers or search a database.

## Typesetting and the full check

The article is self-contained, including its references. No bibliography processor is required. The command below runs the replay, rebuilds the PDF with two warm-up passes and three clean passes, requires a log with no warnings or box messages, checks that the rebuilt PDF text equals the supplied PDF, checks reference coverage and verifies the file checksums. It also runs `check_distance.py`. It needs Python 3.10 or later, pdfLaTeX and Poppler (`pdftotext`).

```sh
sh scripts/gate.sh
```

With the same TeX Live 2025 installation (pdfTeX 1.40.27) the rebuilt PDF is byte-identical, using the fixed timestamp in the script. On another TeX installation the bytes may differ while the text is identical.

## Use of AI tools

OpenAI Codex assisted with drafting, code for the exact computations, literature search and critical reading, a local Qwen model drafted an early README, and Google Gemini (through Antigravity) gave an independent critical review of the draft. The author checked the arguments, ran the computations and takes responsibility for the content. The release packaging (README, citation metadata and checksums) was prepared with Grok Bot, an AI assistant.

## Related work by the author

The CertBounds registry of quantum code bounds is at <https://brsanch.github.io/certbounds/>. A companion preprint on pure quantum codes from elliptic curves in characteristic two is at <https://github.com/Brsanch/elliptic-quantum-lrc>.

## Release and licenses

Preprint. Code (`verify.py`, `check_distance.py`, `scripts/`) is under the MIT license ([LICENSE](LICENSE)). The manuscript is under CC BY 4.0 ([LICENSE-PAPER](LICENSE-PAPER)). File checksums are in [SHA256SUMS](SHA256SUMS), which the gate verifies. Zenodo DOI: [10.5281/zenodo.25221513](https://doi.org/10.5281/zenodo.25221513). Repository: github.com/Brsanch/trace-quotient-stabilizers. Cite with [CITATION.cff](CITATION.cff).
