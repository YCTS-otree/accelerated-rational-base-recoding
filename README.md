# Linear recoding for acceleration in rational bases

[Preprint (PDF)](recoding.pdf) · [LaTeX source](recoding.tex) · [Finite checks](verify.py) · [Checksums](SHA256SUMS)

30 December 2026 · Anonymous AI-assisted preprint · Version 1.9.1

Consider one finite integer orbit $qX_{i+1}=pX_i+d_i$ with $X_0>0$, bounded nonnegative digits and coprime integers $2\le q<p<q^2$. Grouping $m$ digits gives the usual block sum with weights $p^{m-1-j}q^j$. Can a linear combination chosen after seeing the word produce much smaller outputs?

Let $S$ be the forward shift. A nonzero integer polynomial $L$ of degree at most $Km$ produces $w_i=L(S)d_i$ at each complete window. The coefficients have no size limit. We require an integer realization

$$
q^mY_{i+m}=p^mY_i+D w_i
$$

at every such position. All $m$ phases use the same filter and positive integer $D$. The source start $X_0$, multiplier $D$ and initial absolute values $|Y_0|,\ldots,|Y_{m-1}|$ are at most $e^{Km}$ for fixed $K\ge1$.

For each fixed $\varepsilon>0$, Theorem 1 gives a constant $C$ such that for all sufficiently large $m$ every such filter on a prefix of length $\lceil Cm\rceil$ satisfies

$$
\max_i |w_i| \ge p^m m^{-\log p/(2\log(q^2/p))-\varepsilon}.
$$

For any fixed $c>0$, increasing $C$ if necessary, the filters with maximum output at most $cp^m$ collectively miss only $O(\log m)$ roots of $q^mz^m-p^m$. For large prime $m$, if the natural realization fits the height cap, the usual block sum and its negative are exactly the minimizers among filters of degree below $m$. Section 7 shows strict improvement by a different filter at multiples of six on a larger alphabet.

Theorem 7 bounds the total logarithmic saving across strides on one prefix. Theorem 8 studies unfiltered digits with no height cap. It gives a finite inequality at each nonsingular prefix Hankel matrix and a doubly exponential height bound on longer prefixes of length proportional to $(q^2/p)^{2m}$ under the stated source height condition.

Taking the least nonnegative residue at each step produces an infinite word from every fixed positive starting integer when digits $0,\ldots,q-1$ are available. These bounds do not decide whether a positive integer orbit with only binary digits exists indefinitely in base $9/8$.

## Reproduce the finite checks

Use Python 3.10 or later with assertions enabled. The script uses only the standard library. Run it in this directory and compare the output with [verify.stdout.txt](verify.stdout.txt).

~~~sh
python -I -S -B verify.py
~~~

The script checks the following finite cases.

- Natural recoding on 480 combinations of base, starting state and stride, and the composite example of Section 7 on eight strides.
- All 101 binary words of lengths 3, 5 and 7 with nonsingular Hankel matrix of the corresponding order. The tests check 8,334 kernel vectors and 5,028 nonzero cross determinants. Cases with filter degree $\ell=t$ test the finite identities only. The determinant checks do not establish the interpolation bound in Lemma 5.
- Exact minimum common heights in 276 small instances. In 83 of them the selected minimizing witness has even $D$.
- The finite height bound (15) at orders 12, 14 and 20 for strides 2 and 3. Rational enclosures of $\pi e/6$ certify the integer cutoffs. The script excludes every smaller positive multiplier in these six tests.
- Bounded searches on the 32-digit trajectory from 1 in base $3/2$, with strides 2 and 3. The reported coefficient and height caps apply only to these searches.

The finite tests neither determine asymptotic thresholds nor replace the proofs.

## Rebuild the preprint

With Tectonic and its TeX resources available locally, run

~~~sh
mkdir build
tectonic --untrusted --only-cached --keep-logs --outdir build recoding.tex
~~~

The supplied PDF was built with Tectonic 0.17.0. The SHA-256 manifest covers all distributed files except itself. Rebuilt PDF metadata can differ.

AI assistance included mathematical development, drafting and verification. Review has been internal only. There has been no external peer review or formal verification. No priority claim is made.
