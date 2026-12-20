# The two-read feedback endpoint for an imbalanced root prior

Let P(R=1)=p≤1/2 with p>0, with binary reports and two distinct reads. The largest possible gain is p/2. With a floor e on every root-conditional singleton probability and a standard joint TV limit δ on each (root, named pair) from its matched independent star, the gain p/2 is attainable **if and only if**

    e ≤ (1−p)/2,   δ ≥ max(e, p/2, p/4+(1−p)e).

Three reports suffice. This is the radius of the universal endpoint, not a formula for the entire gain curve at biased prior.

## Equality forces two perfect selected branches

Let B0 be first-read Bayes accuracy. With selected branches contributing unconditional improvements g0 and g1, freezing the second address gives gain at most min(g0,g1)≤(1−B0)/2≤p/2. Equality requires B0=1−p, perfect adaptive accuracy and g0=g1=p/2. Thus the starter A is fair under the minority root R=1, and before the second read one may always guess the majority root, even on ties. Each chosen continuation perfectly decodes its active branch; both root values have positive mass on each branch. Orient the two continuations B,C to output R on the branches A=0,1 respectively.

Write s=P(A=0|R=0), x=P(B=0|R=1), x′=P(C=0|R=1), y=P(B=1|R=0), y′=P(C=1|R=0). On the unused branch of AB, either bit must leave the majority root at least tied, or AB alone would surpass 1−p/2. In particular

    (1−p)y ≥ p(1/2−x),
    (1−p)(1−s−y) ≥ px.

The corresponding AC conditions interchange s and 1−s and prime the parameters. Since x,y,x′,y′≥e, these inequalities imply 1−s,s≥e/(1−p); hence the floor bound. The event B=C=1 is impossible under root 0 and has mass p(1−x−x′) under root 1, because their two zero events are disjoint there. The fixed pair BC thus forces x+x′≥1/2.

The joint TVs of AB and AC are exactly

    Δ_B = px + 2(1−p)s y,   Δ_C = px′ + 2(1−p)(1−s)y′.

For example the conditional AB checkerboard has amplitudes x/2 and s y in the two root slices, respectively. Apply the floor and average the two TVs to get δ≥e and δ≥p/4+(1−p)e. Also δ≥p/2: when s≥1/2 use Δ_B≥p[s+(1−2s)x]≥p/2 because x≤1/2, and otherwise use Δ_C.

## Attaining law

Take A fair under both roots. Let x=x′=max(e,1/4) and y=y′=max(e,p(1/2−x)/(1−p)). On its active branch the selected report is R. The other report is 1 with probability 1−2x under root 1 and 2y under root 0; no other random variables are needed. These are valid probabilities, and x,y≤1/2 so the floor holds. Both inequalities above hold: the first by choice of y, the second by e≤(1−p)/2 if y=e, and directly by p≤1/2 if y is the other maximum term. AB and AC score exactly 1−p/2.

For BC the two mixed answers still favor the majority, since (1−p)y≥px: for x=1/4 this is precisely the first inequality, and when x>1/4 we have y=x=e. The improvement on 11 is p(1−2x)≤p/2. The two starter-pair TVs each equal px+(1−p)y, the stated threshold. The remaining pair has TV 2[px²+(1−p)y²] no larger, since x,y≤1/2. The endpoint follows.

At a fair root this recovers [Nemenyi's floor 1/4 and TV radius 1/4](https://github.com/eliottcassidy2000/math/blob/353a01ca739bb3995384b4c613e69de8c3bb6894/research/nemenyi-perfect-feedback-floor-at-quarter-cap.md). The prior-weighted branch savings here use a different benchmark from [Hardy's fair-root high-floor plateau](https://github.com/eliottcassidy2000/math/blob/069148d38f5d6f6f71a5b6c1acfc801eda1163b0/research/hardy-broadcast-high-channel-floor-tv-plateau.md). The method also echoes the [append-interval test](https://github.com/eliottcassidy2000/abstract-structures/blob/32581bb643eba82edada930a8cd055857faa76f9/concepts/exact-vs-noisy-traces/noisy-merge-dag-and-gilbreath-append-interval.md): hitting an endpoint and filling every interior value are distinct tasks; this is not a prime-gap argument.

## Numerical replay

```js
function witness(p,e){
 const x=Math.max(e,1/4),y=Math.max(e,p*(1/2-x)/(1-p)),w=[];
 for(let r=0;r<2;r++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++){
 const [active,other]=a===0?[b,c]:[c,b],z=r?1-2*x:2*y;
 w.push({r,a,b,c,m:active!==r?0:(r?p:1-p)*(other?z:1-z)/2});
 }
 function table(key){const z=new Map();for(const row of w){const k=key(row).join(",");z.set(k,(z.get(k)??0)+row.m);}return z;}
 function score(key){const z=table(o=>[...key(o),o.r]);let s=0;for(const [k,v] of z){if(k.endsWith(",0"))s+=Math.max(v,z.get(k.slice(0,-1)+"1")??0);}return s;}
 const tv=(f,g)=>{const h=table(z=>[z.r,z[f],z[g]]),l=table(z=>[z.r,z[f]]),m=table(z=>[z.r,z[g]]);return [...h].reduce((v,[k,a])=>{const [r,x,y]=k.split(",");return v+Math.abs(a-l.get(r+","+x)*m.get(r+","+y)/(r==="1"?p:1-p));},0)/2;};
 const delta=Math.max(tv("a","b"),tv("a","c"),tv("b","c")),want=Math.max(e,p/2,p/4+(1-p)*e);
 if(Math.abs(delta-want)>1e-10||Math.abs(score(o=>[o.a,o.a?o.c:o.b])-1)>1e-10||Math.abs(Math.max(...[["a","b"],["a","c"],["b","c"]].map(([f,g])=>score(o=>[o[f],o[g]])))-(1-p/2))>1e-10)throw Error("replay");
}
for(let i=1;i<=50;i++)for(let j=0;j<=50;j++){let p=i/100,e=((1-p)/2)*j/50;witness(p,e);}
console.log("2550 endpoint witnesses checked");
```
