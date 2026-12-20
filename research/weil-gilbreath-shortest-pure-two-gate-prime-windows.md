# Sharp spans 42 and 64 for a pure two-gate Gilbreath response

At depths 3 and 7 measured from positive half-gaps, the shortest actual consecutive odd-prime windows showing the following effect have spans **42 and 64**, respectively. This is a different test from [isolating a valuation-two slot in the full fold ledger](https://github.com/eliottcassidy2000/math/blob/851ce55ca401280fd8cce47cfa60454800836679/research/lagrange-gilbreath-all-three-second-carry-global-minima.md).

**Predicate.** The two windows have equal span, matching prime residues modulo 4, and the same fold comparison signs, treating ties as positive. After subtracting the two starts the only difference is an interior site increasing by 4. Use the [one-site signed-chain formula](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md). Require C_0−2C_1≡0 mod 8 while C_2 is odd, so modulo 16 the entire 8-change is due to the length-two chain term. A change of comparison chamber does not qualify.

| Half-gap depth | Start | Relative offsets (not half-scaled) | Apex |
|---:|---:|:---|---:|
| 3 | 54877 | 0,4,30,40,42 | 1 |
| 3 | 23629 | 0,4,34,40,42 | 9 |
| 7 | 6941107 | 0,4,6,12,42,46,52,60,64 | 8 |
| 7 | 8097694747 | 0,4,6,16,42,46,52,60,64 | 0 |

In depth 3 the source index is 2 and the shared fold data are (C_0,C_1,C_2)=(6,11,5); in depth 7 the site is 3 and the data are (56,124,105). The corresponding truncated response counts 6−22 and 56−248 vanish mod 8, whereas adding 4C_2 gives 4 mod 8. The complete prime intervals were separately verified by trial division of every odd site, up to square root. The starts are 1 mod 4 at depth 3 and 3 mod 4 at depth 7. At depth 7, five pairs of negative gates have an odd number of joins; the sum of their odd contributions is an odd bit despite potentially large even contributions elsewhere.

## Exhaustive lower certificate

For starts above 7, the aligned sites cannot cover every residue modulo 3,5 or 7. Enumerate the half-scaled site list 0=x_0<⋯<x_n=H. Track three masks on the cumulative positions x_j (multiplication by 2 does not affect fullness). Prune full masks immediately. For each surviving shape and every interior source, test increasing x_j by 2 with strict order, check the edited shape against the same three primes, and run both signed folds. Then compute the two chain counts with the transfer binom(h'-h,i-i'). This is exhaustive in both edit orientations by sorting the pair by its edited site.

Through the first surviving half-span the search visits 1845 complete wheel shapes for n=4, and 134836 for n=8. At the optimum half-span alone the counts are 518 and 25156. Exactly five oriented shape pairs survive at half-span 21 for n=4, and exactly one at half-span 32 for n=8. These are *wheel candidates*; the displayed actual pair suffices to attain each lower bound and does not make any realization claim for the other four n=4 candidates. For starts 3,5,7, using their actual prime lists, the predicate's coefficient test holds only for start 3 at n=4, source index 2. The relative position there is 4, and either ±4 would collide with a neighboring position. Thus the finite low-start exceptions cannot beat either minimum. The direct recurrence, including the deletion-mask pruning, is below.

```js
const run = function(n,H){let P=[3,5,7],C=Array.from({length:n+1},()=>[]);const c=(h,j)=>j<0||j>h?0:C[h][j];for(let i=0;i<=n;i++)for(let j=0;j<=i;j++)C[i][j]=i?c(i-1,j-1)+c(i-1,j):1;
function fold(t){let a=t.slice(1).map((r,j)=>r-t[j]),key=0,neg=[];for(let h=2;h<=n;h++){let b=[];for(let i=0;i<a.length-1;i++){let v=a[i+1]-a[i],e=v<0;key=(key<<1)|+e;if(e)neg.push([h,i]);b.push(Math.abs(v))}a=b;}return [key,a[0],neg]}
function legal(t){return P.every(p=>new Set(t.map(v=>v%p)).size<p)}
let solutions=[],best=H+1,stats=[];
for(let span=n;span<=H&&span<=best;span++){let leaves=0;const t=[0];function go(x,mask){if(t.length===n){let p=t.concat(span);leaves++;let [key,val,g]=fold(p);for(let j=1;j<n;j++){if(p[j]+2>=p[j+1])continue;let t=p.slice();t[j]+=2;if(!legal(t))continue;let [ky,v]=fold(t);if(ky!==key)continue;let s1=0,s2=0;for(let [h,i] of g){s1+=c(h,j-i)*c(n-h,i);for(let [z,w] of g)if(z>h)s2+=c(h,j-i)*c(z-h,i-w)*c(n-z,w);}if((c(n,j)-2*s1)%8===0&&s2%2===1){solutions.push({span,p,t,j,apices:[val,v],s1,s2});best=span;}}return;}
let remaining=n-t.length;for(let y=x;y<=span-remaining;y++){let nn=mask.map((m,i)=>m|1<<(y%P[i]));if(nn.some((m,i)=>m===(1<<P[i])-1))continue;t.push(y);go(y+1,nn);t.pop();}}
go(1,P.map(p=>1|1<<(span%p)));stats.push([span,leaves]);}
return {n,best,solutions,stats};
};
for (const [n,H,want,num] of [[4,21,21,5],[8,32,32,1]]) {
  const R=run(n,H);
  if (R.best!==want || R.solutions.length!==num) throw Error("wheel");
}
```

The retained prefix phase is the same kind of mark as in [the cap-nine mod-three wheel](https://github.com/eliottcassidy2000/math/blob/942a62886b8ebf1ea6f7e9a79ab8383c9cc3e2e4/research/hardy-gilbreath-cap-nine-depth-two-wheel-125.md), but here the state is a two-shape comparison, not a gap-run bound. The [three-gate chamber collision](https://github.com/eliottcassidy2000/math/blob/bdd18546a8a787c9739e170cd3115e5604a660a3/research/gauss-gilbreath-three-gate-collision-sharp-span-sixty.md) identifies a change of response between different sign boards; here both windows use the same board. The [all-precision carry ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md) uses absolute offsets of negative folds, not this derivative through two gates. These are interior windows and do not concern the left wall of Gilbreath's conjecture.
