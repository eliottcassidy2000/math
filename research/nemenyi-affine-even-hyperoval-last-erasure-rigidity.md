# Affine-plane last-erasure rigidity: exact online surcharge even when the cheap clean cover exists

Extend the [affine-plane committed-direction bound](https://github.com/eliottcassidy2000/math/blob/244434c129b38275a0a55da9366da82c23b2e9c9/research/hardy-affine-plane-one-erasure-unbounded-gap-four-direction-screen.md). A clean capped cover is **not** sufficient for an affordable online cover. The following applies to any affine plane of finite order q (using projective completion and duality), not merely prime fields.

Choose m parallel classes, require b=m−2 folds, allow one announced erasure. Let e=q+2−2m. If

    m>=3, e>=0, e(e+2)<=q−4,

then the exact live success count is

    G=(b+1)q−1.

The same formula holds for e<0 by the elementary cap obstruction (assuming m<=q+1). In particular for every even q>=4 and m=q/2+1, the maximum surcharge q−1 is exact, **even for the explicit hyperoval clean covers of cost (b+1)q−2**. The theorem supplies a band of other direction counts, roughly within sqrt(q)/2 below q/2+1. It does not address every fixed m at prime powers.

## Last-erasure proof

The serial replacement upper bound is G<=(b+1)q−1. Assume an online strategy succeeds with cap N=(b+1)q−2. Follow its clean path. If some direction reaches q−1 successful lines, it cannot finish affordably without completing that direction: a missing line sees N'−n_i incidences and needs bq, which forces n_i<=N'−bq<=q−2. Erase the first subsequent query in that committed direction. This makes affordable completion impossible.

It remains to consider a clean path with no completed or committed direction. Let O count omitted lines at its first b-cover. Because each point is covered by at least m−2 of the m available lines, at most two omitted lines pass through any point. The cap implies O>=q+2. If a_i lines are omitted in class i, summing intersections on any omitted line gives O−a_i<=q, hence a_i>=O−q. All classes are incomplete. Summing gives

    O−q <= q/(m−1)=2q/(q−e).

The numerical hypothesis e(e+2)<=q−4 implies e<q/3 (for q>=4), hence O−q<3; so O=q+2 and the cap is exactly exhausted. Put e_i=a_i−2>=0, sum_i e_i=e.

In the dual projective plane the omitted lines become q+2 points on m rays through O_infty, with a_i points on ray i. No three of these points are collinear except on such a ray. A selected line on ray i corresponds to a dual point P outside the omitted set. Among the q nonradial lines through P, let t count those meeting precisely one omitted point and s those meeting two. Then

    t+2s=q+2−a_i=q−e_i.

Each omitted point on ray j≠i is on exactly a_j−2 tangents off its own ray: there are q nonradial lines through it and precisely O−a_j of them meet another omitted point, in distinct directions. Therefore

    t <= sum_(j!=i) a_j*(a_j−2)
       <= (e−e_i)*(e−e_i+2).

Consequently each selected line has at least

    s >= (q−e_i−(e−e_i)*(e−e_i+2))/2
      >= (q−e(e+2))/2 >=2

distinct tight affine points, where exactly two omissions meet and hence actual coverage is exactly b. The middle inequality follows by subtracting e(e+2); the excess is e_i(2e+1−e_i)>=0.

Now erase the final clean query of the strategy. Its earlier successes number N−1. The erased line's at least two tight points both require one more selected line. With only one further success allowed, no different line can repair both, since two affine lines intersect at most once. The erased line cannot be read again. This proves the chronological lower bound, including the case where a clean cap cover exists. It is a final-fault obstruction, different from excluding every cheap clean shape.

For e<0, 2m>q+2: the same incidence inequality gives O−q<=2q/(q−e)<2, contradicting O>=q+2 without requiring the last-fault argument.

## Explicit characteristic-two cheap clean covers

For q=2^f>=4 the Desarguesian projective dual plane contains the q+2 points

    H={[t:t²:1]:t in F_q} union {[1:0:0],[0:1:0]}.

No line contains three: a line meeting the finite parabola is a polynomial of degree at most two, and a line through either listed point at infinity has only one finite intersection because t and t² are bijections. Each point of H has q+1 other points, hence every line through it is a secant; no tangent. Choose an outside point O, e.g. [0:1:1]. The secants through O partition H into q/2+1 pairs. Choose these rays as the duals of available parallel classes, using O as the dual of the primal infinity line. Omitting H and selecting every other available line gives b=m−2 folds with clean count m(q−2)=(b+1)q−2. Each selected line corresponds to an exterior point P on a secant ray through O. Through P pass q/2+1 secants of H, exactly one radical ray, so it has exactly q/2 tight affine points. Thus even these ideal clean covers have the full live surcharge q−1. This is a distinct obstruction from the [nonprime quotient construction](https://github.com/eliottcassidy2000/math/blob/bc4af668d2d793dac553be6cd2cf334c7287a95f/research/euler-affine-nonprime-four-direction-quotient-counterfamily.md).

Exact projective incidence replay at q=4,8,16,32: respectively 6,30,126,510 selected dual points and 2,4,8,16 tight points per line. 306,828 exact point/secant tests. The clean budgets 6,30,126,510 become live 7,31,127,511. This construction demonstrates why extrapolating a prime-field polynomial obstruction to prime powers would miss the actual online mechanism.

```javascript
function field(f,poly){let q=1<<f;return{q,add:(x,y)=>x^y,neg:x=>x,mul:(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly}return z}}}
function check(F){let {q,add,neg,mul}=F,mt=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>mul(i,j))),at=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>add(i,j)));let sub=(a,b)=>at[a][neg(b)],cross=(a,b)=>[sub(mt[a[1]][b[2]],mt[a[2]][b[1]]),sub(mt[a[2]][b[0]],mt[a[0]][b[2]]),sub(mt[a[0]][b[1]],mt[a[1]][b[0]])],dot=(a,b)=>at[at[mt[a[0]][b[0]]][mt[a[1]][b[1]]]][mt[a[2]][b[2]]];
let H=Array.from({length:q},(_,t)=>[t,mt[t][t],1]).concat([[1,0,0],[0,1,0]]),P=[];for(let x=0;x<q;x++)for(let y=0;y<q;y++)P.push([x,y,1]);for(let z=0;z<q;z++)P.push([1,z,0]);P.push([0,1,0]);let HS=new Set(H.map(x=>x.join())),O=[0,1,1];let secs=[];for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++){let l=cross(H[i],H[j]);for(let k=j+1;k<H.length;k++)if(!dot(l,H[k]))throw Error("triple");secs.push(l)}
let radial=secs.filter(l=>!dot(l,O)),points=0,checkCount=0;for(let p of P){if(HS.has(p.join())||p.join()===O.join())continue;let on=radial.filter(l=>!dot(l,p));if(!on.length)continue;points++;if(on.length!==1)throw Error("radial");let n=0;for(let l of secs){checkCount++;if(dot(l,O)&&!dot(l,p))n++}if(n!==q/2)throw Error("tight points")}
if(radial.length!==q/2+1||points!==(q/2+1)*(q-2))throw Error("counts");return{q,radial:radial.length,points,tight:q/2,checks:checkCount,clean:(q/2+1)*(q-2),live:(q/2)*q-1}}
for(let F of [field(2,7),field(3,11),field(4,19),field(5,37)])console.log(check(F));
```

## Three fresh archive mechanisms

* [March S71m projective/complement/Walsh dualities](https://github.com/eliottcassidy2000/math/commit/f5552fe9da0d5af5e10cc6b7db9f4ad29b16c369): exchange named point and line objects instead of reducing to a scalar coverage count.
* [Even-field star-erasure hyperoval banks](https://github.com/eliottcassidy2000/math/commit/c23abee9e52798d4584bf475a0e67003da962843): hyperovals can give exact static distance margins while the present chronological problem needs an additional last-line repair.
* [Final grouped correction with prefix erasures](https://github.com/eliottcassidy2000/math/commit/7d3643c0cbcaf8067a9fb927a12a824f32c555e3): the final correction is a separate two-point compatibility condition; at our final failed line, one alternate read can hit at most one tight point.

These are marked affine incidence results, not general Jordan-partition, unlabelled tournament or open Erdős conjecture proofs.
