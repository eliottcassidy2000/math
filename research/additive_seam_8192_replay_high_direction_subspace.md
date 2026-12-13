# The 8,192-row seam: a lower bound and one surviving subspace size

Using the exact [4,096-row minimum and nonminimal floor](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md), the unrestricted interval at 8,192 rows is **4,189,110–4,190,208**. The upper endpoint is the standard three-bit pullback, not an optimum claim. Any strict improvement over it has a **512-element high-direction subspace**. This is a replay of the cited general inequalities, supplemented with the site count at the new size.

Put q=8192, and use H=1,046,554 for a nonoptimal half. If even one affine half is optimal, its rigid join bound gives at least 2·1,046,528+4096²/8=4,190,208. Otherwise maximize the inherited three inequalities from [the marked-partner recurrence](https://github.com/eliottcassidy2000/math/blob/4dedd6788c8f6cb16c7c88d690c83f231d8a3097/research/additive_seam_exact_2048_bad_partner_constraint_20261213.md) at each allowed largest direction count m. The minimum is 4,189,109 at m=2893. Flat parity rounds it up by one. The upper witness has 8·binom(1024,2) bad pairs.

Set B=4,190,206, the largest even total below the witness. If M<=B, the direction ceiling is B−4H=3990, and the recurrence forces each direction to lie in one of the two bands 0–386 and 2893–3990. The largest direction must be high by averaging within the nonoptimal halves. The direction triangle inequality closes the high directions under addition (adjoin zero): the sum of distinct high directions has count at least 2·2893−3990=1796, too large for the low band. Write u for the size of the resulting subspace, b=u−1. The inequalities
```
4H+2893 <= 3990b+386(8191−b)
2893b <= B
```
leave exactly u=512 or 1024. Apply the same cross-coset degree correction as at 4,096. With N=q(q/u−1), f(m)=m(q−2m)(q−u)/(2q), P=min(f(2893),f(3990)), T=min(b·2893+f(2893),b·3990+f(3990)), D=2 ceil(P) and k=floor(D/N), the necessary margin is
```
(T−B)b+k[D−N(k+1)/2] <= 0.
```
For u=1024 the margin is 272,063,059.5, impossible. For u=512 it is −894,530,178.25, so the same argument leaves this case open. A relaxation that leaves the case open is not evidence for an actual subminimum board.

## Small replay

Copy the unchanged `model(r)` and its helpers from the cited 4,096 proof. The postprocessing is:
```js
const q=8192,H=1046554,B=4190206,F=model(13).f,h=B-4*H;
let minimum=Infinity,arg=0;
for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++){
 const v=Math.max(4*H+m,F(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m);
 if(v<minimum){minimum=v;arg=m;}
}
if(minimum!==4189109||arg!==2893)throw Error("lower bracket");
for(let m=0;m<=h;m++)if((F(m)<=B)!==(m<=386||m>=2893))throw Error("band");
const sizes=[];
for(let u=2;u<=q;u*=2){const b=u-1;
 if(h*b+386*(q-1-b)>=4*H+2893&&2893*b<=B)sizes.push(u);}
if(sizes.join()!=="512,1024")throw Error(sizes);
for(const u of sizes){
 const b=u-1,N=q*(q/u-1),f=m=>m*(q-2*m)*(q-u)/(2*q);
 const P=Math.min(f(2893),f(h)),T=Math.min(b*2893+f(2893),b*h+f(h));
 const D=2*Math.ceil(P),k=Math.floor(D/N);
 const fourMargin=4*((T-B)*b+k*(D-N*(k+1)/2));
 if(fourMargin!==(u===512?-3578120713:1088252238))throw Error(fourMargin);
}
```
