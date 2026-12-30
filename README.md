# Erdős problem 273 · Covering systems with shifted prime moduli

**Proposed computer-assisted proof · [Peilin Liu](https://github.com/peilinliu66-dev) · 30 December 2026**

The proposed answer to [Erdős problem 273](https://www.erdosproblems.com/273) is **no**. For any finite set of distinct primes $p_i\ge 5$ and any integers $a_i$,

$$
\bigcup_i\bigl(a_i+(p_i-1)\mathbb Z\bigr)\ne\mathbb Z.
$$

This is the finite, distinct-modulus question in [Erdős and Graham, p. 24](https://mathweb.ucsd.edu/~ronspubs/80_11_number_theory.pdf#page=20). There is no bound on the primes or the size of the family.

## Manuscript and computation

The [English manuscript](E273-proof-en.md), [Chinese manuscript](E273-主证明.md) and technical appendices give the reduction, local inequalities, arithmetic bounds and treatment of the infinite tail. An [independent enumeration](check_reduction273.py) gives 303 minimal configurations modulo 144. The argument refines their projections and uses a rank comparison, common residue constraints modulo 6, and rationally weighted local estimates.

At 14:00 UTC on 30 December 2026 the local [tree traversal](graphs/coverindex273.py) closed all 303 roots with 1,187,339 terminal prefixes. This is a check of domain coverage. The local inequalities were checked during the computation. A subsequent rerun of the certificates and the upstream table generators was stopped before completion. No independent verification is claimed. The [verification instructions](REPLAY.md) explain how to use the [numerical inputs](https://github.com/peilinliu66-dev/erdos-273-shifted-primes/releases/tag/e273-data-1). See the release notes for data availability.

### Technical appendices

- [Root enumeration and projection](E273-归约技术附录.md), [initial rational duals](coverreview/E273-有理对偶技术附录.md) and [certificate domains](graphs/E273-证书域技术附录.md)
- [Matching and overlap](lowgain/E273-低段匹配技术附录.md), [low-prime batch estimates](graphs/E273-整组低段的证明.md) and [integer pricing and overflow bounds](graphs/E273-整组高段的证明.md)
- [Early primes](additive/E273-早段算术技术附录.md), [first four middle-range blocks](classical/E273-中段前四段技术附录.md), [middle-range remainder](classical/E273-中段余项技术附录.md) and [late-stage deductions](highgain/E273-晚段扣减技术附录.md)
- [Primes from 5003 onwards and the infinite tail](classical/E273-五千零三以上的证明.md)

## Prior work and assistance

The reference ranks, interval decomposition and two-coordinate compression build on [Pérez's notes and partial results](https://github.com/sergiopereez/erdos-273/tree/ed6ea538330d6f13715472b260fc74db45e1bc7d). The adaptive distortion argument draws on [Dai, Li, Li and Yi, §3](https://arxiv.org/abs/2611.15110). Experiments by Dot informed the work on joint choices of the last two coordinates. Research, computation and writing were assisted by OpenAI Codex and ChatGPT.
