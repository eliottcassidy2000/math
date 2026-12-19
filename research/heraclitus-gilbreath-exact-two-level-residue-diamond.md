# Exact shared-source diamonds close the full parity-only wall audit

2026-12-19. [Littlewood's counterexample](https://github.com/eliottcassidy2000/math/blob/ca82b5f898593ac488909fac44bfdb803019b091/research/littlewood-gilbreath-oriented-sibling-source-read-minimum.md) isolates the problem with independently bounding the two children: the same middle source can get two incompatible values. [The cancellation-only contraction](https://github.com/eliottcassidy2000/math/blob/af1f3da2eef7a0cf58c23eefb3a11e6bb7512871/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md) motivates exploiting forced cancellation in a reverse-path read budget. Here the two-level gate is optimized **exactly for every orientation**, including those where the middle source does not cancel. It is a box-local calculation, not an exact solution of the entire triangle's shared constraints.

## The exact two-level gate

Let x,y,z each range over a bounded progression with common modulus M and known residues r,s,t. Require the measured residues c,d,e of |x−y|, |z−y|, and their absolute difference, respectively. The three signs a,b,g in {−1,+1} designate the orientations of x−y, z−y, and the final difference. Keep only choices satisfying the three congruences a(r−s)=c, b(t−s)=d, g(c−d)=e mod M.

For fixed y and a,b,g, the objective before checking final nonnegativity is
```
(g a)x + g(b−a)y − (g b)z.
```
The feasible x and z are independent given this *one shared* y: each lies in its progression and on the specified side of y. Hence its optimizing value is a fixed endpoint or a clipped nearest allowed value on that side. Projecting feasibility onto y first intersects its progression with simple lower or upper cuts from the outer endpoints. On that progression, the nearest congruent outer value is y plus a fixed offset for each side. As y varies, each chosen x and z therefore has at most one affine breakpoint; those breakpoints are themselves on the y progression. Evaluate the affine objective at the feasible y endpoints and at the at most two internal breakpoints. If the maximum is negative, the selected final orientation is infeasible. Maximizing over surviving branches gives the exact apex maximum in this local box, with constant work independent of the number of possible heights.

In particular, for the three-input counterexample with cap M+1 and residues (0,1,2)→(1,1)→0, the shared result is 0 for every M≥3 and the unfolded tree gives M. The gate applies equally to ambiguous signs. The exhaustive replay below also compares 553,878 small colored boxes, including infeasible ones, against explicit enumeration.


**Sign convention.** Here the right child is b(z−y), not b(y−z), so the middle coefficient vanishes for a=b. Using the ordered differences (x−y,y−z) instead requires opposite signs, as [Parmenides's counterexample](https://github.com/eliottcassidy2000/abstract-structures/blob/03b7ebea979e94c553a5fd0a78682ff09bbc3fca/abstract-concepts/gilbreath-mixed-prime-anchor-gap-read-exact-dynamic-program.md) shows. This proof and its replays do not use the earlier withdrawn contraction budgets. With (x,y,z)=(5,3,1), singleton input bounds and mod-8 child colors (2,2), the shared solver gives apex 0, not 4.

## Actual 8,192-half-gap panel, with measured colors

Use the exact source half-gaps as their individual upper bounds and the canonical residues as lower bounds. At a later site take the better of the old one-level directed cap and the exact two-level cap on the three grandparents, each fed its current derived upper bound. Every genuine integer value remains feasible in both relaxations, so each resulting cap is sound. The layer-by-layer state deliberately forgets shared correlations involving more than these three immediate sources.

On the first 8,192 prime half-gaps starting at 3 and ending at prime 84,053, **mod 4 now certifies all 8,191 later wall depths**, compared with 4,472 under the one-level directional observer. Exactly 3,719 wall bounds decrease, and the maximum wall cap drops from 13 to 1. The input bounds and all measured mod-four gate colors, *including those on the wall*, are supplied by the actual fold. This does not derive those colors from prime structure or prove Gilbreath's conjecture.

With only the common source cap 36 and measured mod-8 colors, the same two-level forward pass certifies 3,602 later wall depths, compared with 151 by the single-gate observer. This is an independent control: it still does not give the full certificate with a common cap alone.

**Parity alone suffices for this bounded panel once all individual source upper bounds are supplied.** At M=2 the one-level observer certifies just 11 later depths; the same shared-source two-level pass certifies all 8,191, strictly improving 8,180 wall caps and reducing the maximum from 33 to 1. No interior mod-4 or mod-8 values are used in this parity run. The internal parity tape can be generated from the entry parities by XOR, because |x−y| and x−y have the same parity. In particular, every nonnegative integer entry tape with the same entry parity and coordinatewise bounded by the given source half-gaps satisfies the measured panel's wall bound. This gives an exact certificate for that box, not a uniform bound on all actual prime half-gaps or all panel sizes.

## Replay

```js
function diamond(M,r,s,t,c,d,e,Lx,Ux,Ly,Uy,Lz,Uz){
 const mod=x=>((x%M)+M)%M;
 let best=-1;
 // A sign is the direction of outer minus middle for each lower child.
 const xup=mod(r-s), xdn=mod(s-r), zup=mod(t-s), zdn=mod(s-t);
 for(const a of [-1,1]){if(mod(a*(r-s))!==c)continue;
 for(const b of [-1,1]){if(mod(b*(t-s))!==d)continue;
 let lo=Ly,hi=Uy;
 if(a>0)hi=Math.min(hi,Ux);else lo=Math.max(lo,Lx);
 if(b>0)hi=Math.min(hi,Uz);else lo=Math.max(lo,Lz);
 lo+=mod(s-lo);hi-=mod(hi-s);if(lo>hi)continue;
 for(const g of [-1,1]){
  if(mod(g*(c-d))!==e)continue;
  const cx=g*a,cz=-g*b,cy=g*(b-a);
  let tx, tz;
  if(cx>0&&a<0)tx=Ux+xdn;
  if(cx<0&&a>0)tx=Lx-xup;
  if(cz>0&&b<0)tz=Uz+zdn;
  if(cz<0&&b>0)tz=Lz-zup;
  const val=y=>{
   const x=cx>0?(a>0?Ux:Math.min(Ux,y-xdn)):(a<0?Lx:Math.max(Lx,y+xup));
   const z=cz>0?(b>0?Uz:Math.min(Uz,y-zdn)):(b<0?Lz:Math.max(Lz,y+zup));
   return cx*x+cy*y+cz*z;
  };
  best=Math.max(best,val(lo),val(hi));
  if(tx>=lo&&tx<=hi)best=Math.max(best,val(tx));
  if(tz>=lo&&tz<=hi)best=Math.max(best,val(tz));
 }
 }}
 return best;
}
const exhaustive=()=>{
let count=0,strict=0;
for(let M=2;M<=5;M++)for(let r=0;r<M;r++)for(let s=0;s<M;s++)for(let t=0;t<M;t++){
 for(let ux=0;ux<=2;ux++)for(let uy=0;uy<=2;uy++)for(let uz=0;uz<=2;uz++){
  const ranges=[r+M*ux,s+M*uy,t+M*uz], [U,V,W]=ranges;
  let expected=new Map();
  for(let x=r;x<=U;x+=M)for(let y=s;y<=V;y+=M)for(let z=t;z<=W;z+=M){
   const C=Math.abs(x-y),D=Math.abs(z-y),E=Math.abs(C-D),k=[C%M,D%M,E%M].join(",");
   expected.set(k,Math.max(expected.get(k)??-1,E));
  }
  for(let c=0;c<M;c++)for(let d=0;d<M;d++)for(let e=0;e<M;e++){
   const got=diamond(M,r,s,t,c,d,e,r,U,s,V,t,W),w=expected.get([c,d,e].join(","))??-1;
   if(got!==w)throw Error(JSON.stringify([M,r,s,t,c,d,e,U,V,W,got,w]));
   count++;
  }
 }
}
return count;
};
if(exhaustive()!==553878)throw Error("exhaustive count");
function panel(K, M, common=false){
 const p=[],prime=new Uint8Array(90000);for(let n=2;p.length<K+2;n++)if(!prime[n]){p.push(n);for(let j=n*n;j<prime.length;j+=n)prime[j]=1;}
 const x0=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2));
 const src=common?Int16Array.from(x0,x=>36-(36-x)%M):x0;
 let u1=src.slice(),u2=new Int16Array(K),u3=new Int16Array(K),a1=x0.slice(),a2=new Int16Array(K),a3=new Int16Array(K),base=src.slice();
 let oldpass=0,newpass=0,improved=0,oldmax=0,newmax=0;
 const mod=x=>((x%M)+M)%M, G=(X,Y,r,s,c)=>Math.max(mod(r-s)===c?X-s:-1,mod(s-r)===c?Y-r:-1);
 for(let k=1;k<K;k++){
  for(let i=0;i<K-k;i++){
   const x=a1[i],y=a1[i+1],c=Math.abs(x-y);
   a3[i]=c;const r=x%M,s=y%M,e=c%M;
   base[i]=G(base[i],base[i+1],r,s,e);
   const U=G(u1[i],u1[i+1],r,s,e);
   let v=U;
   if(k>1&&U>e){
    const j=a2[i]%M,l=a2[i+1]%M,m=a2[i+2]%M;
    const D=diamond(M,j,l,m,r,s,e,j,u2[i],l,u2[i+1],m,u2[i+2]);
    if(D<c)throw Error("invalid shared bound");
    if(D<v)v=D;
   }
   if(v<c||v>base[i])throw Error("bad bound");
   u3[i]=v;
  }
  oldpass+=+(base[0]<=1);newpass+=+(u3[0]<=1);improved+=+(u3[0]<base[0]);
  oldmax=Math.max(oldmax,base[0]);newmax=Math.max(newmax,u3[0]);
  [a1,a2,a3]=[a3,a1,a2];[u1,u2,u3]=[u3,u1,u2];
 }
 return {K,M,end:p.at(-1),oldpass,newpass,improved,oldmax,newmax};
}
const r=panel(8192,4);
if([r.end,r.oldpass,r.newpass,r.improved,r.oldmax,r.newmax].join()!=="84053,4472,8191,3719,13,1")
 throw Error("panel census");
const cap=panel(8192,8,true);
if([cap.oldpass,cap.newpass,cap.improved,cap.oldmax,cap.newmax].join()!=="151,3602,7480,33,33")throw Error("common-cap control");
if(diamond(8,5,3,1,2,2,0,5,5,3,3,1,1)!==0)throw Error("orientation counterexample");
const parity=panel(8192,2);
if([parity.oldpass,parity.newpass,parity.improved,parity.oldmax,parity.newmax].join()!=="11,8191,8180,33,1")throw Error("parity control");
```
