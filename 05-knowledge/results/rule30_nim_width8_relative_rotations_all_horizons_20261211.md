# Relative spatial rotation repairs the width-eight Rule 30–Nim diagonal obstruction

This extends the [unrotated all-horizon classification](https://github.com/eliottcassidy2000/math/commit/89e31c5546acc016c7d5c5c62ccf63fcfae40f69). Use the same cyclic width-eight row rule, field representation, and independent uniform initial rows. A row of weight w and phase r now contributes wX to the old sum and w rho^r R^h(X) to the new sum, where rho rotates the output bits to the left. The rotation applies before multiplication. It is a deterministic readout change, with no additional randomness per row or refresh between passes.

**Exact classification.** With arbitrary nonzero weights and all eight relative phases, independence is achievable at every positive horizon except 6, 13 and 14. Those exceptions persist even if each output row may be composed with any invertible linear map, not just a rotation. The row-map preperiod is 16 and period 40. With weights restricted to 1 through 16 even all eight phases together buy no additional horizon: only horizon one works.

**Efficient repair with full base.** Take one unrotated full bank (all 255 nonzero weights). The only remaining repairable exceptional horizons, modulo the preperiod/period representative, are 7, 19, 46 and 49. In these cases the sole residual orbit is the diagonal. Either fixed extra phase r=5 or r=7, with the full second bank, kills that orbit at all four horizons, and these are the only individual extra phases that do. One can instead append the universal 47 shifted rows in the replay. At horizon 19 (also 49), each single extra row in any phase kills at most 8 out of 255 residual masks, so at least 32 additional nonzero-phase rows are necessary after the full unrotated bank. This does not claim 47 is optimal, or require all 255 unrotated rows in a jointly optimized bank.

## Why the finite test proves the claims

Let W_h(a,b) be the unnormalized single-row Walsh coefficient and L_w the transpose of multiplication by w in the bit pairing. For a phase-r row its factor in the joint coefficient is

    W_h(L_w a, rho^(-r) L_w b).

Independent initial rows multiply coefficients. So a coefficient dies exactly when at least one row gives a zero factor; repeating a pair (w,r) changes no zero set. The axis b=0 requires no tests: every row already vanishes there for a!=0. For any set of phases installed at every nonzero weight, common scalar multiplication on the dual simultaneously acts on a and b and permutes all weights within each phase. Normalize b to 1. The unrotated full spectrum can then have only a=0 or a=1 among positive horizons, as the finite replay checks. The diagonal a=b is invariant under common scalar multiplication. A rotated bank kills it exactly when one factor among its weights is zero, equivalently it kills all its representatives.

At each of 6, 13, 14 the unrotated full bank's output-only orbit survives. This means W_h(0,b) is nonzero for every b!=0, since L_w1 visits all nonzero masks. Any invertible row-wise output relabeling permutes those masks and cannot produce a zero factor with a=0. This obstruction is intrinsic to that single-row output law and does not depend on the Nim basis. In contrast the removable diagonal modes are correlations, not marginal bias.

The replay checks the restricted 128 row types without presuming any extra field symmetry there. At each failing representative at least one nonzero mode remains after installing all types. Common phase rotations cannot fill in for missing field weights. For the full bank repair, the replay checks all 1,020 diagonal tests and computes the maximum one-row kill count across all 1,785 nonzero-phase types.

## Exact replay (JavaScript)

```js

const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));
const wsDef=(f)=>Array.from({length:N},(_,b)=>{
 const a=Int16Array.from(f,x=>p[x&b]?-1:1);
 for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){
  let u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;
 }return a;
});
let f=Array.from({length:N},(_,x)=>x),seen=new Map();
const WL=[];
for(let h=0;;h++){
 const key=f.join(",");if(seen.has(key)){if(h!==56||seen.get(key)!==16)throw Error("period");break;}
 seen.set(key,h);
 const W=wsDef(f);WL[h]=W;f=f.map(step);

}
const pass=(h,a,b,w,r)=>WL[h][rr(T[w][b],r)][T[w][a]]!==0;

const badOut=[],badSame=[],won=[];
for(let h=1;h<56;h++){
  if(T.slice(1).every(L=>WL[h][L[1]][0]!==0))badOut.push(h);
  if(T.slice(1).every(L=>WL[h][L[1]][L[1]]!==0))badSame.push(h);
  for(let a=2;a<N;a++)if(T.slice(1).every(L=>WL[h][L[1]][L[a]]!==0))throw Error("unexpected ray");
  let witness=null;
  for(let b=1;b<N&&!witness;b++)for(let a=0;a<N&&!witness;a++){
    let survives=true;
    test:for(let w=1;w<=16;w++)for(let r=0;r<8;r++)
      if(!pass(h,a,b,w,r)){survives=false;break test;}
    if(survives)witness=[a,b];
  }
  if(!witness)won.push(h);
}
const target=[7,19,46,49].flatMap(h=>Array.from({length:255},(_,i)=>[h,i+1]));
const bank=[[3,5],[13,5],[91,5],[87,5],[15,5],[40,5],[163,5],[53,5],[205,5],[27,5],[141,5],[92,5],[229,5],[38,5],[41,5],[68,5],[8,7],[28,5],[61,5],[119,5],[98,5],[209,7],[238,5],[54,7],[80,7],[197,7],[121,5],[223,5],[117,7],[155,5],[177,5],[224,5],[146,5],[176,5],[7,7],[78,7],[11,7],[242,7],[179,7],[129,5],[10,7],[2,5],[35,5],[251,5],[79,5],[85,2],[225,4]];
const phases=[1,2,3,4,5,6,7].filter(r=>target.every(([h,b])=>
 T.slice(1).some((_,i)=>!pass(h,b,b,i+1,r))));
if(!target.every(([h,b])=>bank.some(([w,r])=>!pass(h,b,b,w,r))))throw Error("bank");
const maxima=[7,19,46,49].map(h=>Math.max(...Array.from({length:7*255},(_,i)=>{
 let w=i%255+1,r=(i/255|0)+1,k=0;
 for(let b=1;b<N;b++)k+=+!pass(h,b,b,w,r);
 return k;
})));
if(String(badOut)!=="6,13,14"||String(badSame)!=="7,13,19,46,49"
 ||String(won)!=="1"||String(phases)!=="5,7"||String(maxima)!=="64,8,16,8"
 ||bank.length!==47)throw Error("classification");
console.log({badOut,badSame,won,phases,maxima,rows:bank.length});

```

The result concerns fixed finite cyclic width eight and the marked readout. It does not prove an all-width repair or any result about the infinite single-seed center column.
