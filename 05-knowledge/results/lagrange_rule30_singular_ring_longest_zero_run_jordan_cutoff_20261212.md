# The longest zero run in a singular Rule 30 ring has three cutoff phases

[Hardy's gap determinant](./hardy_rule30_boolean_jacobian_boundary_rank_20261212.md) counts singular one-step ring response matrices. [Nemenyi's marked determinant](https://github.com/eliottcassidy2000/math/commit/a257565882b2f061217a40922c4335577b34f1e2) gives the bulk number of zeros. The extremal statistic has a different law: its constant depends on the threshold modulo three.

Take a uniform labeled w-site binary ring, conditioned on a singular one-step Boolean response. Let G be the longest run of zero input bits. Write ρ for the positive root of 1−ρ−2ρ³=0, approximately 0.58975451. Uniformly over integer m=log_(1/ρ) w+O(1),
```
Pr(G < m | ring response singular) = exp(−c_(m mod 3) wρ^m) + o(1).
```
The three constants c_0,c_1,c_2 are respectively
```
  (1+ρ+ρ²+ρ³) / [(1+ρ)(1+6ρ²)]   ≈ 0.436628,
  (1+ρ+2ρ²)   / [(1+ρ)(1+6ρ²)]   ≈ 0.465704,
  (2ρ+ρ²+ρ³)  / [(1+ρ)(1+6ρ²)]   ≈ 0.353030.
```
Thus treating lengths as one geometric tail would miss a real phase in this logarithmic cutoff. By the [exact two-step chain defect](./lagrange_rule30_two_step_boolean_chain_defect_jordan_20261212.md), its largest Jordan block at eigenvalue 1 is G−1 in the cutoff regime (apart from the negligible all-zero input). The statement is about a conditioned ensemble of finite inputs, not the single-seed orbit.

## Proof by truncated gaps

Let A(z)=Σ z^(g+1) over positive gaps g not congruent to 0 mod 3, and B(z) the same series over g not congruent to 2. In the gap transfer, these are the transitions from a zero gap to a positive gap and from positive to positive, respectively. The remaining return from positive to zero costs z; consecutive zero gaps are forbidden. Hence the determinant is
```
D(z) = 1−B(z)−z A(z) = (1+z)(1−z−2z³)/(1−z³).
```
Replacing each series by its sum over g<m inserts exactly the condition G<m. The truncated determinant is D_m=D+B_tail+zA_tail. The trace-log identity on cyclic labeled words gives −z D_m'/D_m as the generating function for singular inputs with at least one 1 and all gaps below m. The unconstrained singular all-zero input, when present, adds just one to the denominator count.

Choose one fixed circle of radius r with ρ<r<1 that encloses no other zero or pole of D. On that circle D_m and its derivative converge uniformly to D and D'. For large m there is a unique simple zero ρ_m near ρ, with
```
ρ_m−ρ = [B_tail(ρ)+ρ A_tail(ρ)] / (−D'(ρ)) + O(mρ^(2m)).
```
This follows by Taylor expansion, since the tails at ρ have size O(ρ^m) and their derivatives are O(mρ^m) in an O(ρ^m) neighborhood. Subtracting the simple pole from each logarithmic derivative gives coefficient counts ρ_m^(−w)+O(r^(−w)), uniformly in m, and ρ^(−w)+O(r^(−w)) in the denominator. Thus their ratio is exp(−w(ρ_m−ρ)/ρ)+o(1) on the logarithmic scale.

For m of residue s mod 3, the two omitted sums at ρ have common factor ρ^(m+1)/(1−ρ³). Their remaining polynomials sum, with the extra ρ on the A-tail, to the three numerators above. Also −D'(ρ)=(1+ρ)(1+6ρ²)/(1−ρ³). This proves the cutoff.

## Exact replay

The certificate calculates literal one-step Jacobian ranks and cyclic zero-run lengths for 8,174 nonzero words through width 12. It verifies 130 exact truncated gap counts. For the independently discovered one-step three-way boundary census, see [Heraclitus's calculation](https://github.com/eliottcassidy2000/math/commit/37aa17e06d40a28530d384749e7aec28cd8bc99c) and the [64-state transfer certificate](./lagrange_rule30_ring_two_wall_exact_joint_census_20261212.md).

```js
const check=x=>{if(!x)throw Error("failed");};
function rank(a){let p=[],n=0;for(let v of a)while(v){const k=31-Math.clz32(v);if(p[k])v^=p[k];else{p[k]=v;n++;break;}}return n;}
function maxrun(x,w){let m=0;for(let i=0;i<w;i++)if((x>>i&1)===0){let g=0;while((x>>((i+g)%w)&1)===0)g++;m=Math.max(m,g);}return m;}
let total=0,h=Array.from({length:13},()=>Array(14).fill(0));
for(let w=3;w<=12;w++){
 const mask=(1<<w)-1;const F=x=>(((x<<1)&mask)|(x>>(w-1)))^(x|((x>>1)|((x&1)<<(w-1))));
 for(let x=1;x<=mask;x++){
  const y=F(x),r=rank(Array.from({length:w},(_,j)=>F(x^(1<<j))^y));
  if(r<w){const m=maxrun(x,w);for(let k=m+1;k<=13;k++)h[w][k]++;}
  total++;
 }
}
for(let m=1;m<=13;m++){
 const d=Array(14).fill(0);d[0]=1;
 for(let g=1;g<m;g++){
  if(g%3!==2)d[g+1]--;
  if(g%3!==0)d[g+2]--;
 }
 const f=[0];
 for(let n=1;n<=12;n++)f[n]=-n*d[n]-d.slice(1,n+1).reduce((z,x,j)=>z+x*f[n-j-1],0);
 for(let n=3;n<=12;n++)check(f[n]===h[n][m]);
}
console.log(total+" literal inputs, 130 truncated counts");
```
