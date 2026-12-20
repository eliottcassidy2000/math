# A four-marked branch frame survives into the genus-two Paley second moment

The [all-orbit elliptic Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) averages over branch locations. Here we pin a four-point rational branch frame and average over the last two branch points of a genus-two cover (split or conjugate). For F_7 the frames {∞,0,1,2} and {∞,0,1,3} have exactly 27 completions each, but their mean squared traces are respectively **32/9 and 16/9**. Counting the marks alone loses geometry.

## Statement

Let q be odd and normalize one of the four marks to infinity. Put A={a,b,c}, J=F_q∖A, j=q−3, L(X)=∏_{a∈A}(X−a), and H=Σ_{x∈J}χ(L(x)). Let v be the number of vertices u∈A at which the two signs χ(u−w), w∈A∖{u}, agree. Sample monic squarefree quadratics Q with no roots in A. Then the genus-two double cover y²=LQ has
```
E[a_q²] = [ j(q²−5q+10) + (5−q)(H²−j) + 8v−6j ] / (q²−4q+6).
```
For q≡3 mod 4 the sign relation on A is exactly a three-vertex Paley tournament: v=2 on a transitive triple and v=0 on a cycle. The other quantity H² is the square of the elliptic trace of the original four-mark frame. For q≡1 mod 4 the same result uses symmetric signs, without calling that relation an ordinary tournament.

## Proof

A monic quadratic has q² choices; excluding repeated roots and then the three specified roots gives N=q²−4q+6 by inclusion–exclusion. Excluding an additional x∈J gives D=q²−5q+10 choices for the diagonal. For distinct x,y∈J set r_u=χ((x−u)(y−u)). The unrestricted off-diagonal sum of χ(Q(x)Q(y)) is zero by the free linear and constant coefficients. Repeated quadratics contribute q−2. Among squarefree quadratics containing u the signed sum is −r_u−1: write Q=(X−u)(X−t), use the linear two-point sum −1, then remove t=u. Two prescribed roots u,w contribute exactly r_u r_w; three cannot occur. Thus the off-diagonal entry is 5−q+Σ r_u+Σ_{u<w}r_u r_w.

Multiplying by χ(L(x)L(y)) and summing over ordered distinct x,y converts each term into H_B²−j, where B is the set of roots still in the product and H_B=Σ_{x∈J}∏_{u∈B}χ(x−u). The constant term has B=A. A singleton B={u} has H_B=−Σ_{w∈A∖{u}}χ(w−u); its square is four if the signs agree and zero otherwise. A pair B=A∖{u} has H_B=−1−∏_{w∈B}χ(u−w), with exactly the same squared value. Hence the six proper nonempty subsets have total squared sums 8v. Adding the diagonal jD, the constant contribution (5−q)(H²−j), and 8v−6j gives the formula (equivalently the numerator is j(q²−5q+4)+(5−q)(H²−j)+8v). For the examples the two frames give (H²,v)=(0,2),(16,0). The result is a local point-count identity, not a statement about rational rank or global BSD.

## Exact replay

```js
const q=7, mod=x=>(x%q+q)%q;
const chi=x=>mod(x)===0?0:[1,2,4].includes(mod(x))?1:-1;
for(const lam of [2,3]){
  const L=x=>x*(x-1)*(x-lam);
  const H=Array.from({length:q},(_,x)=>chi(L(x))).reduce((a,b)=>a+b,0);
  let N=0,T=0;
  for(let b=0;b<q;b++)for(let c=0;c<q;c++){
    const Q=x=>x*x+b*x+c;
    if(!mod(b*b-4*c)||[0,1,lam].some(x=>!mod(Q(x))))continue;
    let S=0;for(let x=0;x<q;x++)S+=chi(L(x)*Q(x));
    N++;T+=S*S;
  }
  if(N!==27||T!==(lam===2?96:48))throw Error('conditional moment');
  console.log(lam,H,N,T);
}
```
