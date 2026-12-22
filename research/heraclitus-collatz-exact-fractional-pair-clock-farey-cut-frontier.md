# Exact fractional two-place clocks and complete 128-address cut frontier for density-one five-state Collatz tapes

2026-12-22. Extend [Gauss's fractional prefix forest](https://github.com/eliottcassidy2000/math/blob/98ca0c5273848aeb26da512a1b3a77635b33b56f/research/gauss-collatz-five-state-density-one-fractional-prefix-forest-frontier.md) and [Shannon's two-place forest](https://github.com/eliottcassidy2000/math/blob/bc6d3f61f37ddda9ae10e39e7fc5f7be16574aa8/research/shannon-collatz-complete-four-state-automatic-positive-source-two-place-forest.md). The complete five-state nonperiodic problem remains open. We close two sources of numerical/cut slack at the exact fixed horizon: the recursively truncated match length, and the conservative log-ratio coefficient.

**Result.** On the entire canonical density-one five-state slice (1320 transitions, 19800 masks), exact limiting ordered pair matches have denominators in {1,2,3,4,5,6,7,8,12,14,15,24,28,56}; a common denominator per table and mask is at most **120**, achieved by transition index4332, mask2. Every pair clock reaches equality or repeats within nine steps, maximum cycle length six. This is much smaller than the 4096 grid and is exact, not a rounded lower bound. 428,000 phase-direction pair clocks evaluated, with 110,599 strict differences from the 12-bit lower truncation; largest discrepancy 1/4096.

Re-running Gauss's entire three-stage search with exact matches gives the same 1992,1861,1666 survivors. A second cut with an exact-sign rational slope (below) excludes none of the remaining 1666. Thus at the prescribed 128-address and 128-future-block horizon, the fractional two-place forest optimization is now exhausted in this slice. Larger horizons, other address sets outside the horizon, and stronger methods remain open.

## 1. Exact pair clock, general phase means

Fix a periodic recurrent equality partition and phase r for length-2^k blocks of a finite DFAO. For an ordered state pair i,j, the limiting normalized common forward prefix is 1 if equal in this phase. Otherwise move to phase r−1 and compare the preferred (left) successors. If equal, emit bit 1 and recurse into the other (right) pair. If not, emit bit 0 and recurse into the preferred pair. For the suffix clock exchange left and right. The recurrence is f=(b+f_next)/2. On the finite state consisting of the phase and ordered pair, either hit equality after h steps, with binary integer B emitted, and obtain f=(B+1)/2^h; or repeat after tail a and cycle ell, prefix integer C and cycle integer W, and obtain
    f = [C(2^ell−1)+W]/[2^a(2^ell−1)].
The exact limit follows by contraction; after any prescribed number of levels the unknown remainder is ≤2^(-levels). In particular a non-equal pair may have LIMIT 1, which is not literal equality of full blocks and cannot be used to skip into the next unequal block. The ultrametric inequalities of actual truncated matches survive in the limit.

For a general recurrent phase with rational limiting state odd means μ_r(i), replace each emitted unit bit for the past clock by the rational charge μ_(r−1)(preferred child). Terminal equality now pays μ_r(i). The same finite affine recursion yields the exact normalized odd count in the matched suffix, using a geometric sum on the repeated cycle. This is rigorous by finite-level agreement and a tail bounded by 2^(-levels); it does not assume density one or independent positions. It gives exact rational edge weights for the actual 3-adic forest in Shannon's theorem, and ordinary one-bit charges for the future 2-adic forest. The density-one census below is a special case where all μ=1.

## 2. Exact finite denominator invoice

The full census has phase period 1/2/3 in 18512/976/312 masks. Maximum clock length nine, cycle six; common table scales range through 1,2,3,4,5,6,7,8,10,12,14,15,20,21,24,28,30,35,40,42,56,60,84,105,120. Therefore the exact weight matrices, then ultrametric trees and Kruskal witnesses, need only small integer scales. Gauss's first new example (transition 5117, mask2, phase0) retains the same 11 selected addresses. Unscaled s=218, B2=67.5, B3=38, so the exact witness is 2^571>3^360 (equivalently 2^1713>3^1080). The former dyadic underread is replaced by 405/6. All strict scores can be checked by integer powers.

The following exhaustive pair-clock replay includes an independent 12-step truncation bracket at every evaluated pair. All exact denominators and scales are derived from literal state transition and equality clocks.
```js
const NN=5,NT=5**7;
function blockPhases(T,mask){let c=Array.from({length:NN},(_,i)=>mask>>i&1),one=c.slice(),zero=c.map(x=>1-x),seen=new Map(),ph=[];for(;;){let key=[...c,...one,...zero].join(",");if(seen.has(key))return ph.slice(seen.get(key));seen.set(key,ph.length);ph.push({c,one,zero});let m=new Map;c=T.map(r=>{let key=c[r[0]]+","+c[r[1]];if(!m.has(key))m.set(key,m.size);return m.get(key)});one=T.map(r=>one[r[0]]&one[r[1]]);zero=T.map(r=>zero[r[0]]&zero[r[1]])}}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function rat(a,b){let g=gcd(a,b);return[a/g,b/g]}
function frac(T,P,r,i,j,past){let seen=new Map(),bits=[],B=0n,k=0;for(;;){if(P[r].c[i]===P[r].c[j])return {f:rat(B+1n,1n<<BigInt(k)),k,cycle:0};let key=(r*5+i)*5+j;if(seen.has(key)){let [a,C]=seen.get(key),l=k-a,d=(1n<<BigInt(l))-1n;return {f:rat(C*d+(B-(C<<BigInt(l))),d<<BigInt(a)),k,cycle:l}}seen.set(key,[k,B]);r=(r+P.length-1)%P.length;let d=past?1:0,x=T[i][d],y=T[j][d],bit=P[r].c[x]===P[r].c[y]?1:0;B=(B<<1n)+BigInt(bit);k++;i=T[i][bit?1-d:d];j=T[j][bit?1-d:d]}}
let strict=0,maxErr=[0n,1n],phase={},den={},scaleHist={},maxScale=0n,maxCycle=0,maxPath=0,distinct=0,checks=0,machines=0,maskCount=0,maxEx=null;
for(let p=0;p<NT;p++){let q=p,T=[[0,0],[1,1],[0,0],[0,0],[0,0]];for(let i of [1,4,5,6,7,8,9]){T[i>>1][i&1]=q%5;q=Math.floor(q/5)}let R=new Set([1]);for(let z=0;z<5;z++)for(let i=0;i<5;i++)if(T[i].some(x=>R.has(x)))R.add(i);if(R.size<5)continue;let ss=[0];for(let i=1;i<=128;i++)ss.push(T[ss[i>>1]][i&1]);if(new Set(ss).size<5||!(ss.indexOf(2)<ss.indexOf(3)&&ss.indexOf(3)<ss.indexOf(4)))continue;machines++;
for(let mask=2;mask<31;mask++)if(mask&2){let P=blockPhases(T,mask),scale=1n;maskCount++;phase[P.length]=(phase[P.length]??0)+1;for(let r=0;r<P.length;r++)for(let i=0;i<5;i++)for(let j=0;j<i;j++)for(let past of [false,true]){let a=frac(T,P,r,i,j,past),[f,d]=a.f;let rr=r,ii=i,jj=j,B=0n,k=0;for(;k<12;k++){if(P[rr].c[ii]===P[rr].c[jj])break;rr=(rr+P.length-1)%P.length;let h=past?1:0,x=T[ii][h],y=T[jj][h],bit=P[rr].c[x]===P[rr].c[y]?1:0;B=(B<<1n)+BigInt(bit);ii=T[ii][bit?1-h:h];jj=T[jj][bit?1-h:h]}let D=1n<<BigInt(k);if(P[rr].c[ii]===P[rr].c[jj])B+=1n;let diff=f*D-B*d;if(diff<0n||diff*4096n>d*D)throw Error('bracket');if(diff){strict++;if(diff*maxErr[1]>maxErr[0]*d*D)maxErr=rat(diff,d*D)}den[String(d)]=(den[String(d)]??0)+1;scale=scale*d/gcd(scale,d);maxCycle=Math.max(maxCycle,a.cycle);maxPath=Math.max(maxPath,a.k);checks++;if(d>1n&&d%2n===1n)distinct++}scaleHist[String(scale)]=(scaleHist[String(scale)]??0)+1;if(scale>maxScale){maxScale=scale;maxEx={p,T,mask,phase:P.length,scale:String(scale)}}}}
return {strict,maxErr:maxErr.map(String),machines,maskCount,phase,den,scaleHist,maxScale:String(maxScale),maxCycle,maxPath,checks,distinct,maxEx};
```

## 3. A certified exact-sign max-closure slope

For U=128 positive addresses, s=Σu≤8256 and B3≤s. With common denominator Q0≤120 for the actual pair clocks, the rational ratio (s+B2)/(s−B3) has denominator after reduction at most Q0·8256≤990720, whenever the denominator is nonzero. The exact Farey neighbors bracketing λ=log2(3) at this order are
```
L=1384227/873350 < λ < 301994/190537=U'.
```
The inequalities are integer checks 2^1384227<3^873350, 3^190537<2^301994. The cross determinant is 1 and the sum of denominators 1063887>990720. Thus there is no rational with the permitted denominator strictly between them. For every such cut, a strictly positive score against the *lower* coefficient L is equivalent to a strictly positive score against λ: no ratio can be in (L,λ]. Ratio exactly L is negative for λ and correctly gives zero. When s=B3 the score is positive for nonempty selected set directly. This handles all full cut candidates, not merely already-found witnesses. The exact integer flow objective replaces scale=1000000,L3=1584963 with scale=873350,L3=1384227. For bounded integer capacities, the maximal finite total is <10^15, well within the exact JS integer range.

## 4. Replaying the full cut

Start from [Gauss's pinned standalone script](https://github.com/eliottcassidy2000/math/blob/60b1d95f824984dc3e745a3abe4435c8d0d5970e/research/code/gauss-collatz-five-state-density-one-fractional-prefix-forests.js). Keep the first two stages unchanged. In the third stage replace the constant Q and twelve-level frac routine by this exact one, using gcd, rat and frac from section2 (rename the latter exactFrac). Set Q immediately before every cut2 call at the selected phase.
```js
let Q=1;
function setQ(a,r){let s=1n;for(let i=0;i<5;i++)for(let j=0;j<i;j++)for(let p of [false,true]){let d=exactFrac(a.T,a.phases,r,i,j,p).f[1];s=s*d/gcd(s,d)}Q=Number(s)}
function frac(a,r,past){return Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>{let [x,y]=exactFrac(a.T,a.phases,r,i,j,past).f;return Number(x*BigInt(Q)/y)}))}
```
Use the original Kruskal verifier independently, with Q now varying. In the executed first full exact pass (using the old conservative coefficient), printed counts were 1992,1861,1666, 195 new witnesses. The saved 1666 tables were then rechecked at all phases with the exact-sign slope above, the same 128 addresses and same complete fractional matrices: zero positive cuts, all 1666 retained. Therefore further increasing the fractional bit-depth or tightening the real logarithm coefficient alone cannot reduce this particular bank. We do not claim the fixed finite horizon excludes every possible forest witness.

## Three archival routes
- [May Zeckendorf F/C pair automaton](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e): an actual named pair transition, not a mere Fibonacci count, enables exact smaller clocks; here the first mismatching pair determines a repeating binary fraction.
- [Farey denominator slack register](https://github.com/eliottcassidy2000/math/commit/2e32c7dfcda51ad6ba5fc5076c26491f9bbe4c41): a smaller exact denominator budget lets us cut without paying for the full large clock. The determinant-one Farey neighbors here certify the entire objective's sign.
- [Marked rational arithmetic comparison atlas](https://github.com/eliottcassidy2000/math/commit/404b92b1b73da31efa9d5ed79be169de27898a6d): labeled two-place comparisons require their common frame. Here both valuation forests use a single named address set and exact integer objective, without merging the places.

Read-only Principia inspiration, genuine Collatz parity throughout. No assertion about arbitrary automaticity or Collatz.
