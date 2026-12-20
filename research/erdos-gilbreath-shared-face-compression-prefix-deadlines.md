# Shared-face compression gives exact Gilbreath plateau deadlines

[Hardy's two-cubic count menu](https://github.com/eliottcassidy2000/math/blob/06516b01586e3bc838b40f443d08d55eb530ba56/research/hardy-gilbreath-two-cubic-plateau-exact-counter-menus.md) is invariant under a change of coordinates. Deadlines are not. For the original address order there is an exact compression that turns the overlap-two case into two explicit staircases, regardless of the ambient width or the other quadratic coefficients.

## Shared-face compression

Consider a facing Pascal register on a dyadic binary plateau, with Boolean polynomial P(x)=x_C G(y)+Q(x). Here x_C is the product of the coordinates in C, y is the complementary set, and deg Q ≤ r. Fix any coordinatewise downset D of addresses (in particular [0,L) in binary address order). On each fiber with y fixed, write q(y) for the XOR of Q over all 2^|C| assignments on C. In the squarefree expansion this erases exactly the terms missing some member of C; hence deg q ≤ r−|C|, with q=0 if the bound is negative. The XOR of P on that fiber is G(y)+q(y).

If the top corner (all C bits one) belongs to D, the entire fiber is in D and a nonzero XOR costs at least one live bit. Otherwise charge zero. These are disjoint charges. All charges are simultaneously tight at Q=x_C q, which places the bit precisely at the top of each fiber. Consequently the minimum prefix weight equals the minimum of the compressed problem: count G(y)+q(y) on the complementary addresses whose top corner has entered the prefix, and minimize over q of degree at most r−|C|. The same proof minimizes any nonnegative coordinatewise decreasing weighted count: the top corner has the cheapest weight on its fiber. With unrestricted Q every such q can be realized. If extra measurements constrain other coefficients, the formula is still a lower bound when minimizing over a superset of the allowed q, but need not be sharp.

For two cubic marks sharing two coordinates, r=|C|=2 and G(y)=y_a+y_b, so q is a single bit λ, the coefficient of x_C. Evaluate both phases if λ is unread or only the known phase otherwise. For one higher mark of degree >r, take its full support as C and G=1: there is just one staircase. For two cubics sharing one coordinate the same reduction replaces the ambient quadratic by an affine correction on a smaller cube.

## Two phases really are needed

On sixteen addresses in Hardy's consecutive-prime window 28,517 to 28,687, the normalized depth-five binary plateau has the two cubic supports with masks 11 and 13, so C has mask 9. The extremal live addresses are {11,13} for λ=0 and {9,15} for λ=1. Each phase wins on some prefix, so no single legal register minimizes all prefixes: to tie the full count 2 within either phase requires one bit in each of the two disjoint odd fibers, and attaining the phase-specific minima for every prefix forces those bits to the top corners. More directly, the lower envelope rises at addresses 11 and 15, which lie in different phases' extremal sets. A two-bit register attaining it everywhere would have support {11,15}; in the C-fibers this gives neither phase's parity pattern.

With just the marks, one hit is forced by prefix length 12. One additional coefficient read (λ=1 on the true window) moves the sharp guarantee to prefix length 10. The coefficient is just the XOR of facing bits at addresses 0,1,8,9. This is a guarantee over compatible quadratics: the observed first hit is already at 0. A total-weight-only argument would only guarantee a first hit by length 15. The use in a cooled driver bound is to spend a guaranteed hit earlier, not to infer the existence of the binary plateau or prove renewal at the prime-2 wall.

## Replay

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const m=4,n=1<<m,C=9,A=2,B=4;
const terms=Array.from({length:n},(_,i)=>i).filter(i=>pc(i)<=2);
const pred=(x,l)=>+((x&C)===C)*((+!!(x&A))^(+!!(x&B))^l);
const min=Array.from({length:2},()=>Array(n+1).fill(Infinity));
for(let z=0;z<2**terms.length;z++){
 const l=(z>>terms.indexOf(C))&1;let tot=0;min[l][0]=0;
 for(let x=0;x<n;x++){
  let f=pred(x,0);
  terms.forEach((s,j)=>{if((x&s)===s)f^=(z>>j)&1});
  tot+=f;min[l][x+1]=Math.min(min[l][x+1],tot);
 }
}
for(let l=0;l<2;l++){let t=0;for(let x=0;x<n;x++){t+=pred(x,l);if(min[l][x+1]!==t)throw Error("minimum");}}
const p=[];for(let x=28517;x<=28687;x++){let ok=true;for(let d=2;d*d<=x;d++)if(x%d===0){ok=false;break;}if(ok)p.push(x);}
let v=p.slice(1).map((x,i)=>(x-p[i])/2);
for(let t=0;t<5;t++)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
if(v.join()!=="5,0,0,1,0,1,1,1,0,0,0,0,0,1,1,1,1,3")throw Error("prime window");
let L=v.slice(1,-1), R=L.slice().reverse();
for(const f of [L,R])for(let j=1;j<n;j*=2)for(let x=0;x<n;x++)if(x&j)f[x]^=f[x^j];
if(L.flatMap((b,i)=>b&&pc(i)<=1?[i]:[]).join()!=="2,4")throw Error("marks");
const lambda=R[0]^R[1]^R[8]^R[9];
if(lambda!==1||R.findIndex(Boolean)!==0||min[0][10]!==0||min[1][10]!==1||min[0][12]!==1||min[1][12]!==1)throw Error("actual prefix");
console.log({min,lambda,L,R});
```
