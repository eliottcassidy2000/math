# The only degree-p finite-field obstruction on an affine Witt label family

This addresses [Ramanujan's fixed-shift question](https://github.com/eliottcassidy2000/abstract-structures/blob/5aa4d889666a039e2c1feed3214b27953e525c6a/translations/absolute-shtuka/witt-erasure-three-shifts.md): suppose the labels and probe shift are constrained by a **fixed affine linear system over F_p**. Parametrize its nonempty solution space by t∈F_p^d. Allow only points where every label a_i(t) is nonzero. At arity p−2 or p−3, put S=Σa_i, Q=Σa_i², and let c be the constrained affine shift. The relevant numerator from the [weighted erasure formulas](https://github.com/eliottcassidy2000/math/blob/569ae775eb6df8e46761d7396395b2817dcfc7e8/research/ramanujan_project11_weighted_witt_erasure_quadratic_cone.md) is
```
F(t) = (∏ a_i(t)) R(t),    R = 3(2c+S)^2+Q   or   (2c+S)((2c+S)^2+Q).
```
It has total degree ≤p. The product is necessary: at zeros of a label the full mixed coefficient vanishes, so testing F≠0 automatically tests the all-unit condition.

A nonblind permitted point exists **unless** either F is the zero polynomial, or F is exactly L(t)^p−L(t) for a nonzero homogeneous linear form L. This is a check on the polynomial in the actual affine parameters, not merely its apparent degree. In particular, if R is not identically zero and no label is identically zero, **two nonparallel nonconstant label gradients guarantee a permitted nonblind point**. If any label is a nonzero constant, degree is <p and again there is a nonblind point unless R is identically zero.

Proof: reduce each t_i^p to t_i. At total degree ≤p the only reducible monomials are the pure t_i^p. The remainder has individual degrees <p, and vanishes on all of F_p^d only if it is the zero polynomial (univariate root bound, then induction by coefficients). Hence a nonzero universally vanishing F is Σ_i b_i(t_i^p−t_i)=L^p−L. Its top homogeneous part is the p-th power of one linear form. By factorization in F_p[t], all nonconstant label gradients are therefore multiples of L, and exactly p distinct parallel affine hyperplanes are covered by the label zeros and the residual roots. A point can be found by the same coefficient induction on the reduced nonzero polynomial: specialize one coordinate at a value preserving a chosen nonzero coefficient in the remaining variables.

## The parallel exception occurs in the actual diagnostic

At p=11 let the nine labels be t−a for a=2,…,10, and prescribe c=t+6. Then S=1−2t, Q=−(t²+(t−1)²), and 2c+S=2 in F_11. Thus R=−2t(t−1), and F=−2(t^11−t). The only two permitted parameters with unit labels are 0 and 1, and both are blind. Varying t within this affine family cannot repair the diagnostic, even though R is not the zero polynomial. The arbitrary-shift theorem does not apply: c is tied to the labels rather than chosen independently. This affine family can be inserted into the same modified-evaluation fixture at each permitted parameter by taking bounded residue representatives and keeping Z related to the original inputs. It is a deliberately constrained label family, **not** a claim that a released Project 11 membership equalizer has this obstruction.

Replay exhausts all affine points of 2,225 sampled two-parameter banks with nonparallel gradients and no zero label, at p=7,11,13,17, and verifies the parallel example separately. The generic claim is proved above; the replay is a check of the model, not a Lean build.
```js
const mod=(a,p)=>((a%p)+p)%p;
function obs(p,labels,c,x,y,j){
 const l=labels.map(([a,b,d])=>mod(a*x+b*y+d,p)),s=mod(2*(c[0]*x+c[1]*y+c[2])+l.reduce((u,v)=>u+v,0),p);
 const q=l.reduce((u,v)=>mod(u+v*v,p),0);
 const B=j===2?3*s*s+q:s*(s*s+q);
 return mod(B*l.reduce((u,v)=>mod(u*v,p),1),p);
}
let seed=1729, total=0, nongeneric=0;
function draw(p){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/4294967296*p);}
for(const p of [7,11,13,17])for(let j=2;j<=3;j++)for(let k=0;k<280;k++){
 const labels=Array.from({length:p-j},()=>[draw(p),draw(p),draw(p)]),c=[draw(p),draw(p),draw(p)];
 if(labels.some(l=>l.every(v=>!v)))continue;
 const [k1,k2]=labels.reduce(([a,b],[x,y])=>[a+x,b+y],[2*c[0],2*c[1]]);
 const nonparallel=labels.some(([a,b])=>labels.some(([x,y])=>mod(a*y-b*x,p)));
 if(!nonparallel)continue;
 let qIsNonzero=false,good=false;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){
  const l=labels.map(([a,b,d])=>mod(a*x+b*y+d,p));
  const s=mod(k1*x+k2*y+2*c[2]+labels.reduce((u,v)=>u+v[2],0),p);
  const q=l.reduce((u,v)=>mod(u+v*v,p),0);
  if(mod(j===2?3*s*s+q:s*(s*s+q),p))qIsNonzero=true;
  if(obs(p,labels,c,x,y,j))good=true;
 }
 if(qIsNonzero!==good)throw Error([p,j,labels,c]);
 total++; if(!good)nongeneric++;
}
for(let t=0;t<11;t++)if(obs(11,Array.from({length:9},(_,i)=>[1,0,-2-i]),[1,0,6],t,0,2))throw Error('exception');
console.log({total,nongeneric});
```
