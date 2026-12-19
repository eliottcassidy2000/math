# Counting full-rank Smith gluings with prescribed column jets

This is a local lattice extension of [the fixed residue-frame test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4680fd7ec6f09098325f59d2d4266d5d71f83bb3/research/heraclitus-shared-source-smith-fixed-residue-frames.md). The atlas motivation is [marked integral lattices](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice): keeping the Smith exponents but forgetting which digits are prescribed can erase a gluing obstruction. No absolute descent or Lean reconstruction follows.

Let O be a DVR with uniformizer pi and finite residue field k of order q. The target has diagonal exponents c_i, sorted nondecreasingly. Column j of input h has exponent a_j and prescribed basis jet U_j mod pi^(s_j), s_j>=1. Within each input block the prescribed mod-pi matrix must be invertible. Check entrywise containment first: any prescribed U_ij must vanish mod pi^min(s_j,max(0,c_i-a_j)). If this fails there are no lifts. Otherwise the normalized column Q_j=diag(pi^-c_i)pi^a_j U_j is integral. Its entry modulo pi is free exactly at c_i>=a_j+s_j. At c_i<a_j it is fixed zero; otherwise read the prescribed digit numbered c_i-a_j. All free residues can be chosen independently and any such choice extends to integral U with the prescribed jets. By Nakayama the input columns sum to the target exactly when the reduced Q has full row rank.

Write J_i={j:a_j+s_j>c_i} for the locked columns of row i and f_i=m-|J_i| for its free dimension, with m the total number of columns. Let r_i be the rank of rows 1..i-1 on columns J_i and R_i the rank of rows 1..i on J_i. These ranks are prescribed: J_i is locked on every earlier row. Then the exact number of admissible *normalized residue completions* is the product of row factors

    q^f_i                          if R_i=r_i+1,
    q^f_i-q^(i-1-r_i)              if R_i=r_i,

with zero returned as soon as a factor vanishes. The factor counts extensions of any independent preceding rows, not the number of higher-digit O-lifts. The necessary and sufficient rank tests are

    i <= f_i+R_i   for every i.

Indeed for independent preceding rows their span S has dimension i-1, and its projection to J_i has dimension r_i. The affine space of possibilities for row i either misses S (new locked rank) or meets it in a coset of dimension i-1-r_i. This proves the count inductively. In the new-rank case the inequality is automatic if the preceding prefix is independent, by dimension of the kernel of S on J_i. In the equal-rank case the inequality is equivalent to a strictly positive factor. Equivalently test only the last row of each equal-c level, since all intervening rank increments are at most one. When all s_j=1, at that last row the locked projection has just the same-level block as its possibly nonzero part, recovering the earlier formula.

Minimal hostile: target c=(0,1); two input exponent lists (0,2), with both frames identity mod pi^2. At residue depth one the same two frames admit a gluing. At depth two they do not: the two normalized low columns both reduce to (1,0), and the high columns vanish. Replacing the second identity jet by the jet with entry U_21=pi gives the normalized second low column (1,1) and restores the gluing, with no change in any Smith list or mod-pi frame. This isolates the precise missing digit; it does not impose that digit in the Lean interface.

An exhaustive completion check on 1,707 small generated affine-tail masks over F2, F3 and F5 (up to four rows and five columns, capped at 15,000 completions per mask) agreed with the row product. It can be replayed independently: generate nondecreasing free sets by giving every column a first free row or a never-free marker, assign arbitrary locked values, enumerate q^(number of free entries), and compare Gaussian-elimination counts with the displayed factors.
