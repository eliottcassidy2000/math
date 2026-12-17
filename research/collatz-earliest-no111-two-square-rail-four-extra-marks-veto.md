# The shortest two-square Collatz rail cannot carry four natural extra square marks

At the first no-111 raw-square landing (step four, word 1101), write n for the original seed, y for the landing, z for the smaller square rival. The two retained squares are n+y=q² and z=v². The [independent short-arm replay](https://github.com/eliottcassidy2000/math/blob/88e1672c94c8f13adb6be69885d9559a72deb813/research/collatz-first-no111-square-chord-sharp-thirteen-square-rival.md) confirms the [full two-ray classification](https://github.com/eliottcassidy2000/math/blob/87d5be6bdcb0012e742703dd9e352c17516dd61f/research/collatz-earliest-no111-chord-sharp-thirteen-square-rival.md) at the sharp reverse length 13. On **both** classified rays, every one of n+z, y+z, n−z, y−z is nonsquare. Thus the original chord is the only square pair sum among the three positive heights.

For all solutions of the winning word, let X=128q, Y=27v. Then X²−86Y²=100522, n=(16q²−23)/43, y=(27q²+23)/43. Without using the Pell phases:
- Modulo 5 the norm reduces to q²−v²=3. The only square residues satisfying this are q²=4, v²=1. Hence n≡y≡2 and both n+z and y+z are 3 mod 5.
- Modulo 7 the equation is 2q²−v²=1. Since n≡2q²−2, n−z≡−1 mod 7.

For y−z the phase information is needed for this proof. In (ℤ/23)[√86], put ε=10405+1122√86. The two-ray classification uses 404+27√86 at exponent 63 mod 288, and 404−27√86 at exponent 225 mod 288. Exact modular multiplication gives ε^288=1, and the two phase states are 20+9√86, 20−9√86. Thus q≡21, z≡18 and y≡10 mod 23 on both rays. Their difference y−z is 15 mod 23, a nonsquare. The simpler whole-norm test at 23 does not give this last exclusion: for example (q²,v²)=(1,1) satisfies the norm reduced modulo 23 and gives y−z≡13, a square residue there. The marked Pell phase cannot be replaced by that local conic alone.

These restrictions are for the shortest square rival on this chord. They are not a claim about longer reverse words or other landings.
