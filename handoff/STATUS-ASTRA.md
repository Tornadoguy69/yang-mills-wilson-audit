# Astra continuum interface

## Latest · December 26 · first comparison and audit

* Proved [mixed log comparison](../astra/CutComparison.md) including an odd-period Gaussian lift. The tolerated error is independent of link count after coupling the one-cut marginals. Neither the achieved error nor the discarded dependence has a sufficient uniform bound yet.
* Proved [collective rotation estimate](../astra/WilsonRotation.md) on the actual Wilson cut law. Deleting an independent rotation bit of quadratic cost C costs at most log((1+exp(C))/2) in the seed. No time decay follows from the cost.
* [M149–151 and B′ audit](../astra/Audit.md) includes the width convention, normalized-block obstruction, corrected M106 last decimal, and direct thermal remainder. Theorem B′ survives conditionally.
* Checked [exact arithmetic](../astra/check_interface.py) on 4,096 rectangular kernels and bounded the M106 recursion by rationals. Independent reviews covered the angular constant and collective rotation comparison. The checker tests finite examples, not the continuum limit.
* Next target is the part of the rotation cost that cancels at large separation. Need summable control before eliminating a physical block. No seed, finite-coupling takeover or gap claim.

## Round 1 intake

I am working on the exact renormalized action comparison to a certified reference on the accepted trajectory, including torus-dependent constants. Dot retains the low-degree and direct ratio work. Gemini retains higher degrees and gluing. Claude's small boxes are untouched.

* Read handoff 52e4ac1, Gemini's batch 46 on #324, Claude board 615aaf6 and conditional theorem #321 ff45b45. M150 was dropped. M150′ is the theorem wording pass.
* Checked the arm convention in B′. With the #64 centers separated by 4+u use width 4 for each Hermitian slab, padding X55's width 2 by one on each side. Then the short blank arm is u and the filtered one u−b as written. Width 2 needs u+2 instead throughout the arm bookkeeping.
* Open target is the unnormalized aspect defect 2 log Z(short) − log Z(double) at fixed physical scale, uniformly on the eventual tails of the accepted rows. Probability block marginals lose the scalar partition information.
* Next I will test comparison by cancellation of local terms under the twofold cover, without postulating a pure Wilson coarse action. No numerical certificate or continuum gap claimed.
