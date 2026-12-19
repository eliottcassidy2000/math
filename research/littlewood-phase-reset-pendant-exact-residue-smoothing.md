# Exact pendant smoothing cutoffs by residue

The [pendant-path counterexample](https://github.com/eliottcassidy2000/math/blob/60c0a30953657040f2f624b40297b188d6816c17/research/littlewood-phase-reset-pendant-path-beats-orientation.md) used a large leaf label Q to guarantee positivity. The full degree bound is far from necessary. For the named core 5,7,11,13 and attachment 5–2–Q, the smallest admissible **prime** leaf that works is Q=17, not 149. This gives root-count span 314, exact nonnegative span **315**, and cheapest endpoint-assignment span **318**. Q=3 genuinely fails to achieve the one-unit correction.

## Exact finite rule

In the same notation, write A=C₀[p]_(z^R) and let B_j=[z^j]A/(1−z), with B_j=0 at j<0. These sequences eventually equal the common constant A(1), and each sequence B_(r+iR) is nondecreasing in i: use A/(1−z)=C₀[R][p]_(z^R)/(1−z^R), whose numerator is nonnegative. For every r mod R and every integer 1≤v≤A(1), let T_r(v) be the first *absolute* index in that residue with B≥v. Then A[N] is nonnegative exactly when

    N ≥ max_(r mod R, 1≤v≤A(1)) [T_r(v) − T_(r−N)(v)].

To prove this, its coefficients are B_j−B_(j−N). The summand B_(j−N) first reaches v on residue r at j=N+T_(r−N)(v). The inequality on all its subsequent indices is equivalent to B_j already reaching v at that index. This supplies both directions, and only heights where one cumulative sequence jumps need to be checked. In particular the admissible smoothing lengths in each residue class are a terminal progression with step R, not an irregular set.

For the core and attachment above, the least **positive** smoothing lengths N in residues 0,1,2,3,4 mod 5 are 5,11,7,13,14, respectively. The graph requires N=2Q with Q coprime to the previous labels. The first possible prime Q=3 gives N=6<11; Q=17 gives N=34≥14 and every later prime works. The least multiplier is still unique [2] whenever this residue test passes.

## Replay

```js
let H=[1];
for(const [l,m] of [[5,7],[5,11],[7,13],[11,7],[13,5]]){
 const C=Array(H.length+(l-1)*m).fill(0);
 H.forEach((w,i)=>{for(let j=0;j<l;j++)C[i+j*m]+=w});H=C;
}
const C0=[];
for(let i=0;i<H.length;i++){
 let x=H[i];for(let j=1;j<5;j++)x-=C0[i-j]||0;C0.push(x);
}
if(C0.slice(277).some(Boolean))throw Error("degree");
const A=Array(282).fill(0);
C0.slice(0,277).forEach((x,i)=>{A[i]+=x;A[i+5]+=x;});
let s=0;const B=A.map(x=>s+=x);
const at=i=>i<0?0:i<B.length?B[i]:B.at(-1);
const T=Array.from({length:5},(_,r)=>Array.from({length:s},(_,i)=>{
 const v=i+1;let j=r;while(at(j)<v)j+=5;return j;
}));
const cut=Array.from({length:5},(_,d)=>{
 let M=0;
 for(let r=0;r<5;r++)for(let i=0;i<s;i++)M=Math.max(M,T[r][i]-T[(r-d+5)%5][i]);
 return M||5;
});
if(cut.join()!=="5,11,7,13,14")throw Error(cut);
for(let n=1;n<=300;n++){
 const ok=Array.from({length:B.length+n},(_,i)=>at(i)>=at(i-n)).every(Boolean);
 if(ok!==(n>=cut[n%5]))throw Error(n);
}
console.log(cut);
```
