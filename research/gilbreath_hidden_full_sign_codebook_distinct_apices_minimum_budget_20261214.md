# The exact price of hiding the whole sign cube with distinct final heights

Fix d≥1 and a modulus M≥2. Choose one positive right tail and one positive integer left seed for **each** of the 2^d strict sign words. Require the seeds to agree modulo M at **every** folded row, including the top and apex, but require all final integer heights to be distinct. This combines the [fully invisible two-track straddle](https://github.com/eliottcassidy2000/math/blob/f5ae7f2bca9723a9deaa6a88250eaad96ea169cf/research/gilbreath_invisible_straddle_sharp_budget_20261214.md) with the [full fixed-tail codebook](https://github.com/eliottcassidy2000/math/blob/46ad88fc1b9495093fd86e2fc8345f904b7dd42f/research/gilbreath_fixed_tail_complete_sign_codebook_minimum_seed_span_20261214.md). Keeping only the top residue costs order 2^d M; keeping the entire transcript invisible **and** keeping final heights distinct costs order 4^d M.

Write W=2^d−1 and A=(W²+(4^d−1)/3)/2. Then the exact minima, achieved simultaneously, are:

| Modulus | Total driver S | Largest selected left seed |
| --- | ---: | ---: |
| M even | M A−M/2+1 | M(A+W)+1 |
| M odd | M(A+W−1)+1 | M(A+2W)+1 |

The depth-two modulus-two example needs total driver 14 and largest seed 21 in the optimal integer model. Actual consecutive-prime witnesses below exhibit the whole phenomenon at depth two for M=2,3,4; no unproved prime distribution assumption enters those finite checks.

## Branch lengths and the shared residues

Put ℓ_j=b_j−Σ_(i>j)b_i for the common driver b. Full strict branching implies ℓ_j>0 for every j by the earlier fixed-tail criterion. On each finite final chamber, the last height is a bijective isometry to an interval (0,U). The multiset of finite upper limits U contains ℓ_j exactly 2^j times, plus there is one unbounded chamber. To verify this, at every split, an existing upper bound U becomes b and U−b. The copy of b contributed at step j has multiplicity 2^j, and the descendant preserving that particular upper bound subtracts every subsequent driver. Accordingly S=Σ 2^j ℓ_j, also obtained directly by the backwards recursion for b. The unbounded chamber is x>S, with final value x−S.

Let c_i be the common modular residue before the i-th fold, with c_d the output residue. Since every word occurs, both signs occur at every fold. Thus c_(i+1)=c_i−b_i and 2c_(i+1)=0 mod M. It follows that ℓ_j≡c_j+c_d mod M; for j≥1 this is a self-negative residue. The first ℓ₀ has no such constraint because the initial residue can be chosen. The final heights are positive and lie in one residue class: for odd M they are multiples of M, for even M they lie either among multiples of M or among M/2+Mℤ. The latter even choice is strictly cheaper for all finite thresholds, so use it in the lower bound and construction.

Sort the groups of equal prescribed ℓ values by their upper limits, listing group j with weight w_j=2^j (ties may be broken arbitrarily). Let B_j be the cumulative weight up to that group. To fit distinct positive final heights under the finite caps, the j-th cap must be strictly above the B_j-th smallest allowable value. For odd M the cheapest cap is M(B_j+1) if j≥1 and MB₀+1 if j=0. For even M it is MB_j if j≥1 and MB₀−M/2+1 if j=0. If the even final residue is zero, its analogous cheapest caps are higher by M/2. Since Σ_j w_j B_j=(W²+Σ w_j²)/2=A independently of ordering, summing the minimum caps with their weights gives the stated sharp S lower bound.

For the largest seed bound, suppose the final height on the unbounded chamber has rank t in the full positive final lattice. Compared with the basic assignment to finite chambers, the cap of every group with B_j≥t must gain at least M (the t-th value is unavailable). Their total weight is ≥max(0,W−t+1). The unbounded seed equals S plus its final value, which is a+(t−1)M, with a=M/2 for the cheaper even case and a=M for the odd case. Thus its lower bound is the minimum S plus a+MW, giving the displayed last column. Choosing the even zero residue only increases both terms.

## Realizing both minima

Take the caps at their lower bounds in the group order j=0,1,…,d−1 and recover b backwards from the definition of ℓ. They are strictly increasing in that order and all positive. Assign the W smallest positive final residues to the respective finite chambers in increasing cap order, and the next residue to the unbounded chamber. Invert the affine map on each chamber to get the unique seed. All these seeds are positive integers. They agree mod M: b_j is a multiple of M for all j≥1, and b₀≡1−a mod M. Running the comparisons backward from the common self-negative final residue a fixes every row after the first at a and every initial seed at 1 mod M. All assigned final values are distinct. The inverse Pascal formula g_i=Σ_(j≤i) binom(i,j)b_j gives one positive exact right tape with these drivers. The constructed maximum seed is the one from the unbounded chamber and achieves the lower bound.

## Actual prime banks and replay

For M=2 the common right half-gaps are (9,3), and the four apices are 5,1,3,7 in sign-word order. For M=3 the tail is (18,6) and apices are 6,3,9,21. For M=4 the tail is (15,3) and apices are 6,2,10,22. Each bank agrees pointwise mod 2M in its prime labels and mod M at every folded row. These are interior examples; the exact minimizer theorem is for integer tapes and makes no unproved claims about actual prime banks at arbitrary depth.

```js
function construction(d,M){
 const W=2**d-1,T=(4**d-1)/3,A=(W*W+T)/2,a=M%2?M:M/2;
 let Q=0;const ell=Array.from({length:d},(_,j)=>{Q+=2**j;return a+(Q-1)*M+(j?a:1);});
 let S=0;const b=ell.slice();for(let j=d-1;j>=0;j--){b[j]+=S;S+=b[j];}
 const expected=M*A+(2*a-M)*(W-1)+(a-M+1);
 if(S!==expected)throw Error("budget");
 const span=M*(A+(M%2?2:1)*W)+1;
 let rows=[{left:0,right:Infinity,s:1,c:0,word:""}];
 for(const u of b){
  const next=[];for(const r of rows){
   const t=(u-r.c)*r.s;if(!(r.left<t&&t<r.right))throw Error("branch");
   for(const [left,right] of [[r.left,t],[t,r.right]]){
    const sign=Math.sign(r.s*(left+1/2)+r.c-u);
    next.push({left,right,s:r.s*sign,c:(r.c-u)*sign,word:r.word+Number(sign>0)});
   }
  }rows=next;
 }
 const finite=rows.slice(0,-1).sort((r,s)=>r.right-r.left-(s.right-s.left));
 const data=finite.concat(rows.at(-1)).map((r,i)=>({x:(a+i*M-r.c)*r.s,r}));
 const sigs=new Set(),ap=new Set(),md=x=>(x%M+M)%M;
 for(const {x,r} of data){
  if(!(x>r.left&&x<r.right&&md(x)===1))throw Error("seed");
  let h=x;for(let j=0;j<d;j++){h=Math.abs(h-b[j]);if(md(h)!==md(a))throw Error("transcript");}
  sigs.add(r.word);ap.add(h);
 }
 if(sigs.size!==2**d||ap.size!==2**d||Math.max(...data.map(o=>o.x))!==span)throw Error('capacity');
 return [S,span];
}
for(let d=1;d<=7;d++)for(let M=2;M<=11;M++)construction(d,M);
const banks=[{"M":2,"a":9,"g":3,"b":6,"examples":[[5,[7417,7433,7451,7457]],[1,[14029,14033,14051,14057]],[3,[7369,7393,7411,7417]],[7,[36389,36433,36451,36457]]]},{"M":3,"a":18,"g":6,"b":12,"examples":[[6,[484927,484951,484987,484999]],[3,[91867,91873,91909,91921]],[9,[1364491,1364533,1364569,1364581]],[21,[3392341,3392443,3392479,3392491]]]},{"M":4,"a":15,"g":3,"b":12,"examples":[[6,[427733,427751,427781,427787]],[2,[50549,50551,50581,50587]],[10,[1688509,1688543,1688573,1688579]],[22,[7217429,7217527,7217557,7217563]]]}];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
for(const {M,a,g,b,examples} of banks){
 let tr=null;
 for(let i=0;i<4;i++){const [last,p]=examples[i],q=[];for(let j=p[0];j<=p.at(-1);j++)if(prime(j))q.push(j);
  const h=p.slice(1).map((v,k)=>(v-p[k])/2);let x=h[0],k=0;const t=[p.map(u=>u%(2*M)).join(),x%M];
  for(const u of [a,b]){if(x===u)throw Error("zero");k=2*k+Number(x>u);x=Math.abs(x-u);t.push(x%M);}
  if(k!==i||x!==last||String(p)!==String(q)||h[1]!==a||h[2]!==g||tr&&String(t)!==String(tr))throw Error("fixture");tr=t;
 }
 if(new Set(examples.map(o=>o[0])).size!==4)throw Error("distinct");
}
```
