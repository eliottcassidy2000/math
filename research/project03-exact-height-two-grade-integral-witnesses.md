# Exact integer height for same-address logarithmic overlap lifts

The [marked mixed-grade witness theorem](https://github.com/eliottcassidy2000/math/blob/2250edba73bb4ce21f5f534c4892a350470f8d7d/research/project03-marked-mixed-grade-overlap-crt-witnesses.md) gives a prime-by-prime sufficient multiplier for a named two-grade overlap. For the same pair of grades one can find the **exact minimum coefficient height**, allowing cancellation at every prime before committing to a multiplier. This is a finite arithmetic lattice result, not a height theorem for an absolute shtuka.

Fix odd p, N≤3(p−1), and a named overlap axis j with 2≤j≤N−2(p−1). Write l=j+p−1. Consider only polynomials xU^j+yU^l with x,y integers and U=log(1+T), modulo T^(N+1). Measure height by max(|x|,|y|) in these named U coefficients. We require integral coefficients in the T basis and a nonzero mixed-overlap axis at p; in this range the latter is v_p(x)=1. We do not require a specified nonzero phase at p or triviality of every other primary component.

## Exact two-dimensional lattice

Use signed Stirling numbers s(n,j), so n![T^n]U^j=j!s(n,j). The desired integral lattice is the intersection, over n≤N, of
```
j!s(n,j) x + l!s(n,l) y = 0 mod n!.
```
Maintain a triangular basis (a,b),(0,c), a,c>0 and 0≤b<c. A new congruence acts on the two basis coordinates as u k+v h mod m. If g=gcd(u,v)>0 and i u+k' v=g, the determinant-one change to columns (i,k') and (v/g,−u/g) sends the row to (g,0). Scale its first column by m/gcd(g,m), then restore triangular form by Bézout on the first coordinates. This takes the exact kernel, not just a lattice contained in it. Start with the standard basis.

The marked local theorem gives v_p(a)=1: no p-local valid pair has x outside p Z_p, while x=p has a p-local lift on the named grades. Localization of the exact integer lattice preserves that first-coordinate ideal. Thus the remaining condition is that x=ka with p not dividing k. By sign symmetry we may take k>0. For each such k pick the centered residue of kb mod c for y, which is optimal on that fiber. The witness at k=1 bounds the search, so no untested k can improve the answer once ka exceeds the best height.

## Examples

| p,N,j | Triangular basis data (a,b,c) | One shortest (x,y) |
|---|---|---|
| 3,6,2 | (60,4,6) | (60,−2) |
| 5,12,2 | (55440,44352,60480) | (55440,−16128) |
| 5,12,3 | (30240,48,480) | (30240,48) |
| 5,12,4 | (15120,12,360) | (15120,12) |
| 11,30,2 | (12716829012888000,174173666494464000,319318388573184000) | (25433658025776000,29028944415744000) |

The last axis shows why clearing only the first named coefficient optimally is not enough: the shortest whole witness uses twice the smallest positive x. At p=5,j=2 it is also useful to distinguish the exact 55,440 height from the coarse multiplier height (which clears each non-p denominator independently).

## Exact replay

```js
function solve(p,N,j){
const l=j+p-1, B=BigInt;
let fact=[1n];for(let n=1;n<=N;n++)fact.push(fact.at(-1)*B(n));
const S=Array.from({length:N+1},()=>Array(N+1).fill(0n));S[0][0]=1n;
for(let n=1;n<=N;n++)for(let d=1;d<=n;d++)S[n][d]=S[n-1][d-1]-B(n-1)*S[n-1][d];
function eg(a,b){if(!b)return [a<0n?-a:a,a<0n?-1n:1n,0n];const [g,u,v]=eg(b,a%b);return [g,v,u-(a/b)*v];}
const mod=(x,m)=>(x%m+m)%m;
let a=1n,b=0n,c=1n;
for(let n=j;n<=N;n++){
const A=fact[j]*S[n][j],F=fact[l]*S[n][l],m=fact[n];
const u=A*a+F*b,v=F*c;const [g,i,k]=eg(u,v);if(!g)continue;
const kstep=m/eg(m,g)[0];
const x1=a*i*kstep,y1=(b*i+c*k)*kstep,x2=a*(v/g),y2=b*(v/g)-c*(u/g);
const [h,s,t]=eg(x1,x2);
const det=x1*y2-x2*y1;
a=h;c=det/h;if(c<0n)c=-c;b=mod(s*y1+t*y2,c);
}
const P=B(p);
if(a%P!==0n||a%(P*P)===0n)throw [p,N,j,a];
const norm=(x,y)=>{if(x<0n)x=-x;if(y<0n)y=-y;return x>y?x:y;};
const near=(v,c)=>v*2n>c?v-c:v;
let best=c+a, wit=[];
for(let k=1n;k*a<=best;k++)if(k%P){
 const y=near(mod(k*b,c),c),h=norm(k*a,y);
 if(h<best){best=h;wit=[];}if(h===best)wit.push([k*a,y]);
}
return JSON.stringify([p,N,j,[a,b,c],best,wit],(_,x)=>typeof x==="bigint"?String(x):x);
}
for(const [p,N,j,w] of [[3,6,2,"60"],[5,12,2,"55440"],[5,12,3,"30240"],
 [5,12,4,"15120"],[11,30,2,"29028944415744000"]]){
 const got=JSON.parse(solve(p,N,j));if(got[4]!==w)throw Error(JSON.stringify(got));
}
```
