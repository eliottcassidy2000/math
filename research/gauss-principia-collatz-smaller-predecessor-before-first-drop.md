# A smaller inverse predecessor before the original orbit first drops

[Principia’s public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) distinguishes stationarity of an inverse-fiber minimum from direct orbit descent. [Riemann’s equal-budget transfers](https://github.com/eliottcassidy2000/math/blob/49d2c521439a786a7086cf6c697782826a0b543b/research/riemann-principia-collatz-equal-budget-endpoint-transfers.md#overlapping-unit-transfers-reduce-the-cost-to-ar4) show that overlapping edits can lower a predecessor by two. The new test here requires the *original* path never to fall below its start before the inverse certificate works.

There is an explicit family at **every accelerated depth r≥12**. Its two valuation words are
$$
a_r=(\underbrace{1,\ldots,1}_{r-3},2,6,1),\qquad
b_r=(3,\underbrace{1,\ldots,1}_{r-6},2,2,1,1,3).
$$
They have the same total r+6. Whenever a positive odd x realizes a_r, the actual positive odd predecessor x−2 realizes b_r and has exactly the same depth-r endpoint. **Every one of the r original iterates is strictly above x.** Thus inverse-fiber strong induction certifies this entire parity cylinder without a direct drop inside the tested window.

## Exact identities and the observed example

For a word w with partial sums A_j, write its affine endpoint as $(3^rx+C(w))/2^{A_r}$, where $C(w)=\sum_{j=0}^{r-1} 3^{r-1-j}2^{A_j}$. At r=12 the carries are 659441 and 1722323, so $C(b_r)-C(a_r)=2\cdot3^r$. Prepending 1 to a_r sends its carry to $2C(a_r)+3^r$. Inserting 1 immediately after the leading 3 of b_r sends its carry to $2C(b_r)+3^{r+1}$. This proves the difference identity by induction. On reversing from the common positive odd endpoint, the single congruence gives integer inputs at each step and the exact positive valuation letters. Positivity is automatic: each inverse numerator is $2^a z-1>0$ for positive odd z and a≥1. Hence the predecessor really is x−2, not a formal rational ghost.

For the original word, every prefix satisfies $2^{A_j}<3^j$. Before the last three letters this is just $2^j<3^j$. At the last three positions use $A_{r-2}=r-1$, $A_{r-1}=r+5$, and $A_r=r+6$; each inequality holds at r=12 and strengthens as r increases. The positive affine terms then keep every waypoint strictly above x.

The least positive depth-twelve seed is **445439**, with exact cylinder $x\equiv445439\pmod{524288}$. It reaches 903035 after twelve accelerated steps, never getting below 445439 along the way. Its penultimate value is 602023. The rival **445437** takes the other word to 903035, falling to 167039 immediately. The matching depth is a real merge: after any earlier *synchronous* meeting the deterministic suffix would agree, contradicting the last valuation letters 1 and 3.

## Sharp first possible depth within the strict-slope equal-budget test

At depths r≤11, no pair with these three requirements exists: equal total valuation, equal endpoint class, and a strictly lower rival for an original word all of whose prefix slopes exceed one. Enumerate only totals r≤A≤floor(log₂3^r), compare C modulo 3^r, and require that the larger carry belong to the rival. The scan **does not** exclude an original word whose affine intercept keeps a particular small input above its start despite some slope at most one, and it does not exclude rivals with a different total valuation.

~~~js
function scan(r){const caps=[0];for(let j=1;j<=r;j++){let s=caps[j-1];while(2**(s+1)<3**j)s++;caps.push(s)}const max=caps[r];const power=Array.from({length:max+1},(_,i)=>2**i);const mod=3**r;
 let best=null, ct=0, sites=[];
 for(let A=r;A<=max;A++){
  const asc=new Map();
  function go(i,a,C,w,strict){
   if(i===r){if(a!==A)return;const u=C%mod;if(strict){let v=asc.get(u);if(!v||v.C>C)asc.set(u,{C,w});}else{const q=asc.get(u);if(q&&q.C<C&&(!best||C-q.C<best.diff))best={r,A,w1:q.w,w2:w,diff:C-q.C};}return;}
   const newC=3*C+power[a];
   for(let k=1;k<=A-a-(r-i-1);k++){
    if(strict&&a+k>caps[i+1])break;
    go(i+1,a+k,newC,[...w,k],strict);
   }
  }
  go(0,0,0,[],true);ct+=asc.size;if(asc.size)go(0,0,0,[],false);
 }
 return [r,ct,best];}
for(let r=2;r<=12;r++){const z=scan(r);if(Boolean(z[2])!==(r===12))throw Error("depth");console.log(z);}
~~~

**Archive bridges.** [First-crossing and signed common exits](https://github.com/eliottcassidy2000/math/blob/3ebb278428242972a286908247d3c4a3045138a9/research/lagrange-collatz-signed-common-exit-exact-first-meeting.md) keep a named meeting distinct from a drop. The [Zeckendorf–Ferrers width audit](https://github.com/eliottcassidy2000/math/blob/main/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) supplies a useful second distinction: holding the final budget fixed leaves a changing interior carry. The [field-clock threshold test](https://github.com/eliottcassidy2000/math/blob/b16d679a8525b76593223e7f459401a2dc05a2ac/research/hadamard-principia-collatz-effective-multiple-field-clocks.md) highlights why a family of finite cylinders does not yet say how any one infinite orbit visits them. This result makes the inverse route strictly stronger as a finite certificate on these cylinders; it does not establish a generic hitting theorem or prove Collatz. Principia was read only.
