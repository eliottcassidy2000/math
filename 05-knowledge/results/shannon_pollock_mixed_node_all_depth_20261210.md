# Split and nonsplit Pollock nodes at every prime-power depth

This extends [Euler's 29-adic split-node calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796934067454669) to the geometrically irreducible singular fibers of genuinely mixed pairs. It gives exact local counts, not an integer Pollock theorem.

In depressed coordinates, the tetrahedral, octahedral and icosahedral shapes are respectively
```
x³/6 − x/6,   2x³/3 + x/3,   5x³/2 + x/6 + 4/27.
```
Dodecahedral is the tetrahedral subsequence T(3n−2), a unit reparametrization at p>5. Take two distinct shapes f=Ax³+ax+c, g=By³+by+d and p>5, p≠29. A singular affine residue must be at x₀²=−a/(3A), y₀²=−b/(3B); if the two roots exist there are four distinct critical target residues. Indeed the squared centered critical values are −4a³/(27A), −4b³/(27B), nonzero and distinct at these primes, so their signed sums are distinct. There are no singular points at infinity. The cubic is geometrically irreducible: any line factor forces equal invariants a³/A=b³/B, by substituting a nonhorizontal/nonvertical line and comparing degrees. The relevant distinct invariants are −1/36, 1/18 and 1/540; only the last two collide at a prime >5, namely 29.

For any one such target residue, put ε=χ_p(−ABx₀y₀), and let r count the solutions of A z³+B=0 in F_p. The exact number of smooth affine points in that fiber is
```
S = p − r − ε.
```
To see this, translate the node to the origin, and parametrize by lines through it. Along a ray of direction [u:v] the equation is a square in the ray parameter times a linear factor, with quadratic term 3Ax₀u²+3By₀v² and cubic term Au³+Bv³. Every direction except a tangent yields a unique second intersection, possibly at infinity. A tangent cannot also annihilate the cubic term, or it would be a line component. Thus the smooth affine points number (p+1)−(1+ε)−r.

Lift the critical inputs uniquely to Z_p, and let t₀ be the actual critical target. Write N_k(t) for the number of ordered pairs mod p^k at target t, s=min(k,v_p(t−t₀)), and δ_k=N_k(t)/p^k−S/p. Then:

| chart | s<k | s=k |
| --- | --- | --- |
| split, ε=+1 | (s−1)(1−1/p) | 1+(k−2)(1−1/p) |
| nonsplit, ε=−1 | 0 if s odd, 1+1/p if s even | p^{k−2ceil(k/2)} |

The split last entry includes k=1, when it equals 1/p. To prove this, each smooth residue contributes p^{k−1} lifts. On the local node disk, translate to the critical inputs and absorb the factors 1+X/(3x₀) and 1+Y/(3y₀) into p-adic square roots, producing the exact nondegenerate binary quadratic, by bijections modulo every p^k. In the split case this is uv up to a unit with both coordinates divisible by p. For s<k there are s−1 choices of positive v_p(u); each contributes normalized count 1−1/p. For s=k≥2 the two divided coordinates have product divisible by p^{k−2}; the geometric tail gives 1+(k−2)(1−1/p). In the nonsplit case the form is a unit times the norm in the unramified quadratic extension. The norm has valuation twice the common uniformizer valuation, and on units it maps onto units with constant fibers; counting one norm residue gives 1+1/p in the even nonzero case. A zero norm residue mod p^k forces divisibility by p^{ceil(k/2)} in both coordinates, giving the last entry. The quadratic form is a nonsplit torus in this chart, not two separately liftable lines.

For p≡3 mod4, changing either critical input's sign exchanges split with nonsplit, producing exactly two of each. For p≡1 mod4 all four share the same type; both possibilities occur. All four tetrahedral/icosahedral nodes at 61 are nonsplit, while all four tetrahedral/octahedral nodes at 73 are split. Octahedral/icosahedral already has both types at 7. In particular, a singular target can have an entire infinite sequence of odd-valuation layers giving no nodal lifts at all, while the neighboring even-valuation layers all give the same finite contribution. This is distinct from the split logarithmic spike at 29.

## Exact replay (Node, 252 checks)

```js
console.log((()=>{
const mod=(a,m)=>((a%m)+m)%m;
const inv=(a,m)=>{let x=0,y=1,r=m,s=mod(a,m);while(s){let q=Math.floor(r/s); [x,y]=[y,x-q*y];[r,s]=[s,r-q*s]}return mod(x,m)};
const pol=[[1,6,-1,6,0,1],[2,3,1,3,0,1],[5,2,1,6,4,27]], vals=(i,m)=>pol[i].map((v,j)=>j%2?0:mod(v*inv(pol[i][j+1],m),m)).filter((_,j)=>j%2===0);
const value=(a,b,c,x,m)=>mod(mod(a*mod(x*x,m)+b,m)*x+c,m);
let checks=0, examples={}; 
for(let p=7;p<=79;p+=2){if(p===29||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
const X=Array.from({length:p},(_,i)=>i), squares=new Set(X.map(i=>i*i%p));
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
 const [a,b,c]=vals(i,p),[A,B,C]=vals(j,p);let cr=[];
 for(let x of X)for(let y of X)if(mod(3*a*x*x+b,p)===0&&mod(3*A*y*y+B,p)===0)cr.push([x,y,mod(value(a,b,c,x,p)+value(A,B,C,y,p),p),squares.has(mod(-a*A*x*y,p))?1:-1]);
 const r=X.filter(x=>mod(a*x*x*x+A,p)===0).length;
 for(const [x,y,t,sign] of cr){let actual=0;for(let u of X)for(let v of X)if(mod(value(a,b,c,u,p)+value(A,B,C,v,p)-t,p)===0)actual++;if(actual!==p-r-sign+1)throw Error(JSON.stringify([p,i,j,t,sign,actual]));checks++}
 if(cr.length===4){
 const key=i+""+j+":"+cr.map(c=>c[3]).sort(); if(!examples[key])examples[key]={p,cr,r};
 for(let k=2;k<=(p<=19?4:2);k++){
 let m=p**k, [a,b,c]=vals(i,m),[A,B,C]=vals(j,m);
 let U=new Uint32Array(m),V=new Uint32Array(m);for(let x=0;x<m;x++){U[value(a,b,c,x,m)]++;V[value(A,B,C,x,m)]++}
 const lift=(x,a,b)=>{for(let pk=p;pk<m;pk*=p){let found=false;for(let z=0;z<p;z++){let y=x+pk*z;if(mod(3*mod(a*y,pk*p)*y+b,pk*p)===0){x=y;found=true;break}}if(!found)throw Error("lift")}return x}
 for(const [x,y,,sign] of cr){const x0=lift(x,a,b),y0=lift(y,A,B),t0=mod(value(a,b,c,x0,m)+value(A,B,C,y0,m),m);
 for(let s=1;s<=k;s++)for(const unit of [1,2]){
 let t=mod(t0+unit*p**s,m);let actual=0;for(let z=0;z<m;z++) actual+=U[z]*V[mod(t-z,m)];
 let extra=sign===1?s===k?(1+(k-2)*(1-1/p)):Math.max(s-1,0)*(1-1/p):s===k?p**(k-2*Math.ceil(k/2)):s%2===0?1+1/p:0;
 if(Math.abs(actual-m*((p-r-sign)/p+extra))>1e-6)throw Error(JSON.stringify([p,i,j,k,s,actual,m*((p-r-sign)/p+extra)]));checks++
 }
 }
 }
 }
}}
return {checks,examples};
})());
```
