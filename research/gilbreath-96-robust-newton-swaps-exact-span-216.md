# Ninety-six Newton swaps with two erasures: exact minimum span 216

The 32-row Newton bank with two erased adjacent swaps needs at least 96 swaps. Among banks with that minimum count, the **exact minimum physical span is 216** (max site minus min site). This closes the [span ≥197 obstruction](https://github.com/eliottcassidy2000/math/blob/87fb770a6b474d9b9aa4293ab26a085c489d464b/research/gilbreath-newton-swap-erasure-residue-tree-even-compactness.md) with a two-wheel transfer and an exact witness. It is an integer-generation result after erasures, not a one-use signed correction.

## A necessary two-wheel hole problem

Normalize the board to have first occupied site 0, last occupied site 191+h. The h unused sites are holes between adjacent disjoint pairs. Modulo 32, each left-endpoint class must have at least three sites, since a unit Newton chart modulo 2 has one per class mod 32. So every class has exactly three and every physical residue occurs exactly six times. Modulo 31 a unit chart needs every class, so left endpoint counts are three plus a nonnegative surplus of total three. The occupied physical sites modulo 31 are six per class plus three dominoes of surplus (each surplus left endpoint contributes at its own class and at the next one).

For 1≤h≤24, each hole is uniquely x=k+32m, where the hole columns k run through 0,…,h−1 once and 0≤m≤6. Its mod-31 address is v=k+m, without wrap. All holes must have distinct v in 0,…,h+5, and the six addresses left over must tile by three ordinary dominoes. There is no cyclic seam because residue 30 has no excess when h≤24. The sorted physical holes must alternate parity beginning with even, since all the occupied intervals tile by adjacent pairs. In each row m therefore the selected columns k must alternate parity, because x≡k mod 2.

Let u_m be the expected parity entering row m, for m=0,…,7, in physical order; even is 0. The row's even-minus-odd hole count is u_(m+1)−u_m. Thus u_0=0, u_7=h mod 2. Even and odd left endpoints must each number 48. An alternating sum of sorted hole positions converts this equality into
```
   Σ_(k even)m_k − Σ_(k odd)m_k = 3 if h odd, −3 if h even.
```
Indeed if h=2j+1 the total size of even-left occupied intervals equals (sum of even-index holes minus sum of odd-index holes)−j; it must be 96. If h=2j, that size is 192+j plus the same signed sum; again it must be 96. The signed contribution of the columns k alone is j in the odd case and −j in the even case. In row variables the shift sum is 6u_7−Σ_(m=1)^6u_m, so **exactly three of the six intermediate bits are one**. Only 20 boundary words are possible.

Process columns k in increasing order. Store the seven expected row-parity bits, a seven-position mask of already used addresses v≥k, and the parity of the trailing uncovered run on the mod-31 strip. Choosing row m uses v=k+m, toggles that row's expected bit and finalizes address k. Each covered address must end an even uncovered run, and the final tail must also be even. The replay finds **no** survivor for h=1,…,24; h=0 uses only even left endpoints. At h=25 the wrap-around domino must be allowed, and the explicit witness below sits precisely there.

## A span-216 witness

Use the 48 even left endpoints 0,2,…,94, then the 48 odd left endpoints 121,123,…,215. The only holes are the 25 consecutive sites 96,…,120. Modulo 31 the three surplus left endpoint classes are 1, 28 and 30 (giving a surplus domino across the 30-to-0 seam). The numerical witness check below uses the actual left endpoints rather than a truncated strip. For every prime through 216 the erasure cut has size ≥3. The primes achieving exactly 3 are 2,3,5,29,31. For p>216, any 32 remaining distinct endpoints have distinct residues mod p and form a unit chart.

For completeness, the residue tree checks that after any two deletions some 32-point selection balances each p-adic level. Such a selection has p-unit Vandermonde/Newton determinant because its pair valuations are minimized at every level, just as for consecutive addresses. The remaining columns generate the integer lattice iff they have full rank at every prime. The unit subset can depend on the prime.

~~~js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function possible(h){
 for(let u=0;u<64;u++)if(pop(u)===3){
   const init=u<<1, goal=u|((h&1)<<6);
   let layer=new Set([init]);
   for(let k=0;k<h;k++){
     const next=new Set();
     for(const s of layer){
       const r=s&127, mask=(s>>7)&127, g=(s>>14)&1;
       for(let m=0;m<=6;m++){
         const x=k+32*m;
         if(x===0||x===191+h||((r>>m)&1)!==(k&1)||(mask>>m&1))continue;
         const M=mask|(1<<m);
         if((M&1)&&g)continue;
         next.add((r^(1<<m))|((M>>1)<<7)|(((M&1)?0:g^1)<<14));
       }
     }
     layer=next;
   }
   for(const s of layer){
     if((s&127)!==goal)continue;
     let m=(s>>7)&127,g=(s>>14)&1,ok=true;
     for(let j=0;j<6;j++){if(m&1){if(g){ok=false;break}}else g^=1;m>>=1;}
     if(ok&&!g&&!m)return true;
   }
 }
 return false;
}
for(let h=1;h<=24;h++)if(possible(h))throw Error("short bank at "+h);
function erase(r,p,A){
 let K=1;while(K<r)K*=p;
 const go=(X,z,k)=>{
  if(!k)return Infinity;
  if(z>=K||k===1)return X.length;
  const b=Math.floor(r/(z*p)),u=k-p*b;
  if(u<0||u>p)return 0;
  const C=Array.from({length:p},()=>[]);
  for(const x of X)C[Math.floor(x/z)%p].push(x);
  const low=b?Math.min(...C.map(T=>go(T,z*p,b))):Infinity;
  if(!u)return low;
  const s=C.map(T=>go(T,z*p,b+1)).sort((a,b)=>a-b);
  return Math.min(low,s.slice(0,p-u+1).reduce((a,b)=>a+b,0));
 };
 return go(A,1,r);
}
const A=[...Array.from({length:48},(_,j)=>2*j),...Array.from({length:48},(_,j)=>121+2*j)];
const primes=[];for(let p=2;p<=216;p++)if(!primes.some(q=>p%q===0))primes.push(p);
const margins=primes.map(p=>[p,erase(32,p,A)]);
if(A.length!==96||A.at(-1)+1!==216||A.some((x,i)=>i&&x-A[i-1]<2)||margins.some(([,s])=>s<3)||String(margins.filter(([,s])=>s===3).map(([p])=>p))!=="2,3,5,29,31")throw Error("span-216 replay");
~~~

Compare the [all-grade unit ladder](https://github.com/eliottcassidy2000/math/blob/41ec479daf69e1170e7e48fbfe2b7ebb4f2c716f/research/gilbreath-literal-newton-unit-all-grades-optimal-support.md), where the slot count was also sharp before the width was addressed, and the [phase-histogram law](https://github.com/eliottcassidy2000/abstract-structures/blob/18ed0480624dbff5df5236edf77691a628bcf817/concepts/marked-integral-lattice/dyadic-phase-histogram-popcount-law.md), where exact projection gives a lower bound but not a physical layout. Here the third ingredient is one-dimensional tiling at the boundary of the two residue projections. No consecutive-prime statement follows.
