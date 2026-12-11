# Three prime-power charts suffice to detect a failed endpoint clock

This continues the [composite endpoint criterion](https://github.com/eliottcassidy2000/math/commit/ea7561af70fb493554584ea6d4d8341633ff8173). Euclid independently gave the composite necessity in [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796957746135919), following his composite sufficiency and Euler's prime subgroup criterion. Here is the sharp locality of the synchronization condition.

**Theorem.** Let q be coprime to 6 and u a unit modulo q. If 2 belongs to ±<u> over every product of at most three distinct full prime-power factors of q, it belongs to ±<u> over q. Three is sharp, even for the literal 16-visible Collatz fork.

**Proof.** In local chart i let r_i=ord(u_i). For each sign s for which u_i^j=s*2 is solvable, it prescribes a unique residue j_i(s) modulo r_i. If both signs are allowed, then -1 lies in <u_i>, r_i is even, and switching signs shifts the residue by r_i/2. Hence the odd part of the prescribed residue does not depend on the allowed sign, in every chart (trivially for a single-sign chart). Passing every pair implies all odd-part CRT conditions.

Choose a pivot z with maximal v_2(r_z). For a given sign, the entire problem now consists of membership in the allowed-sign set at z and, for each i other than z, membership in the set of signs allowed at both z and i and satisfying j_i(s)=j_z(s) modulo 2^v_2(r_i). In fact, comparison to the pivot enforces every other 2-primary comparison because the moduli are nested. For each pair with pivot the admissible-sign set is nonempty. If the intersection were empty, two of the sets would force opposite signs, and the corresponding triple with pivot would fail. The case of one or two factors is covered by assumption. This proves the assertion.

**Sharpness.** For the literal fork u=(2^90/3^43)^2, the three primes 7,113,233 are all coprime to the translation difference. Their order, positive phase, negative phase are respectively (3,2,none), (56,6,34), (116,80,22). The pairs involving 7 pass with +, since the others have orders coprime to 3. The 113/233 pair passes with - only: the relevant gcd is 4, the positive phases are 2 and 0 mod 4, and the negative phases both 2 mod 4. Hence 184303=7*113*233 is a genuine three-chart failure. Its proper-divisor projections have a one-exception spectrum after any full joint tour (each projection may see several of its own tours), but there is a primitive additive frequency of conductor 184303 witnessing failure. This follows from the primitive-conductor converse and the fact that every proper divisor passes. No infinite Collatz conclusion is implied.

~~~js
const A=2n**90n,B=3n**43n,c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const D=d-(A+B)*c;
const out=[];
for(const p of [7,113,233]){
 const P=BigInt(p);if(D%P===0n)throw Error("translation");
 let i=1n;while(B*B*i%P!==1n)i++;
 const u=A*A*i%P;let x=1n,j=0,a=-1,b=-1;
 do{if(x===2n)a=j;if(x===P-2n)b=j;x=x*u%P;j++;}while(x!==1n);
 out.push([j,a,b]);
}
if(JSON.stringify(out)!=="[[3,2,-1],[56,6,34],[116,80,22]]")throw Error("phase");
~~~
