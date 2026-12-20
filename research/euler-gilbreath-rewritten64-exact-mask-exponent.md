# The rewritten 64-guard individual-mask exponent is exact for this template

[Shannon's 48-class certificate](https://github.com/eliottcassidy2000/math/commit/0c9b122f837c9a1a09d0d9940ddbb75152b9a26e) gives a sufficient exponent \(0.94636551326\ldots\). The same coefficient is necessary for **a single common dilation making every mask locally admissible**, within this periodic template. In every unit class, the finite graph at Shannon's threshold (or the union threshold if unlisted) covers all vertices by components with an anchor or a **zero raw-displacement cycle**. A winding cycle alone would not give the upper certificate.

## Why the upper certificate lifts

As in the [exact union cutoff](https://github.com/eliottcassidy2000/math/commit/9b8b95bf269a6077094071a10539a917715a7e3d), after division by \(P\), write normalized coordinates in units \(P/p\). The anchor or edge starts at \(ua\bmod P+a/p\) cyclically, and a forward physical switch of raw length \(d\) shifts by \(ud\bmod P+d/p\). At limiting length \(k\), build the integer-cell graph with anchors and edges present on each of their first \(k\) cells. For any actual vertex with coordinate \(v\), use the integer cell \(j=\lfloor v-C/p\rfloor\bmod P\) as its limiting root. A fixed limiting path from this root lifts step by step starting at the actual vertex, with drift from the sum of signed raw lengths divided by \(p\), relative to the same fractional position. Formally its current coordinate equals the corresponding integer cell plus \(\{v-C/p\}+(C+\sum\pm d)/p\) modulo \(P\). Paths to anchors or around a selected cycle have bounded length depending only on the fixed template. Choose \(C\) larger than this maximum raw drift plus the maximum start correction (and a fixed margin). For sufficiently large \(p\), and when \(n\ge kp/P+C'\) for a sufficiently large template constant \(C'\), every used incidence is present: the left margin is nonnegative by the choice of \(C\), and the right margin is within the extra \(O(1/p)\) length allowed by \(C'\). For a backward traversal, test the edge start at the actual tail reached after the step. The same estimate applies there. A zero raw-displacement cycle closes in the actual wheel. It lifts as a cycle, including parallel two-edge cycles, for large \(p\): distinct limiting vertices cannot merge under bounded drift. Hence each actual component has an anchor or a cycle. Orient a cycle to cover its vertices, or start from the anchor, and orient spanning trees away from the covered seeds. This chooses one endpoint per physical switch and covers all actual residues, giving a mask that fails admissibility at that prime.

For the lower direction the union gap works in the unlisted classes; at the 48 improved classes use the already checked anchorless tree at length \(k-1\) and its finite lift. These lower certificates, together with the all-class upper certificate, squeeze the threshold within \(O(1)\) in \(n-kp/P\). Fixed-modulus prime averaging gives the claimed exact asymptotic exponent; no optimality over other templates or prime realization is asserted.

## Reproduce the all-class check

Use the rows *with the edits applied* in the [rewrite proof](https://github.com/eliottcassidy2000/math/commit/34c43c91e9d012873de54b491e77d4d6c622446a) and the representative table T from [Shannon](https://github.com/eliottcassidy2000/math/commit/0c9b122f837c9a1a09d0d9940ddbb75152b9a26e).

~~~js
let P=0,A=[],E=[],U=[];
for(const [g,m,d,s] of rows){
 A.push(P,P+g,P+g+m,P+g+m+2*s);
 E.push([P+g+m+s-d,2*d]);
 U.push(P,P+g,P+g+m,P+g+m+s-d,P+g+m+s+d,P+g+m+2*s);
 P+=g+2*m+2*s;
}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const par=new Int32Array(P), sz=new Int32Array(P);
const wt=new Int32Array(P), good=new Uint8Array(P);
function find(i){
 if(par[i]===i)return i;
 let p=par[i],r=find(p);
 wt[i]+=wt[p]; return par[i]=r;
}
const threshold=new Map(T.map(([u,g,k])=>[u,k]));
let checked=0;
for(let u=1;u<P/2;u++)if(gcd(u,P)===1){
 let k=threshold.get(u);
 if(!k){
  let a=U.map(t=>u*t%P).sort((x,y)=>x-y);
  k=P+a[0]-a.at(-1);
  for(let i=1;i<a.length;i++)k=Math.max(k,a[i]-a[i-1]);
 }
 for(let i=0;i<P;i++){par[i]=i;sz[i]=1;wt[i]=0;good[i]=0;}
 for(const a of A)for(let j=0;j<k;j++)good[(u*a+j)%P]=1;
 for(const [a,d] of E)for(let j=0;j<k;j++){
  const x=(u*a+j)%P,y=(x+u*d)%P;
  let b=find(x),h=find(y),w=d+wt[x]-wt[y];
  if(b===h){if(w===0)good[b]=1;continue;}
  if(sz[b]<sz[h]){[b,h]=[h,b];w=-w;}
  par[h]=b;wt[h]=w;sz[b]+=sz[h];good[b]|=good[h];
 }
 for(let i=0;i<P;i++)if(par[i]===i&&!good[i])throw Error([u,k,i]);
 checked++;
}
if(checked!==2560)throw Error(checked);
~~~

The weighted union-find tracks raw displacement along the evolving spanning forest. A redundant edge is a usable cycle precisely when the discrepancy of that edge and the forest path is zero. The untested 2,560 classes are reflections of those tested: at integer length \(k\), reflect cell \(j\) to \(k-1-j\bmod P\), taking \(u\) to \(-u\) and preserving the physical edge data in each reflected traversal. The full check passes. This prices local mask admissibility only.
