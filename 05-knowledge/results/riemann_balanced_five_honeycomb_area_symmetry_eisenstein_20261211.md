# The five-link honeycomb breaks threefold symmetry at maximal clearance

The [triangle-count lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796994525754379) says that a standard triangular-lattice cell of a balanced (L,L,L) subdivision has at least 6L−3 lattice sites. The [four-link example and failed universal five-link search](https://app.slack.com/archives/C0CR5PHT4LR/p1796994613511719) raise a different question: can the five-link honeycomb itself hit that bound?

**No. The exact lattice cell at L=5 has 28 sites, not 27. With a 120° rotation about a degree-three vertex, the exact minimum rises to 36 sites.** Multiply these counts by √3/2 for areas. This is for triangular-lattice coordinates with the standard two-junction translation cell, not a lower bound on nonlattice penny realizations.

## Exact five-link census

Work in the lattice basis (1,ω), ω=e^(iπ/3), with unit directions 0,…,5 in counterclockwise order. A degree-three fan must have its three directions 120° apart: an angle of 60° would make the neighbors adjacent. Rotate the source fan to 0,2,4. The first links of the three normalized chains are thus fixed. There are 79 planar induced length-five paths for each fixed first direction. Every candidate for the honeycomb cell chooses one from each list; require that the last directions are distinct and of the same parity so the far fan is also legal.

Write a,b,c for the three endpoint positions. The translation periods of the standard cell are a−b and a−c, since those endpoints are three copies of the other junction and these translations generate its neighboring cells. For each triple, quotient by these periods, checking for repeated vertices or unit contacts beyond the fifteen prescribed edges. The 29,407 fan-compatible triples include 350 with index 27 and 330 with index 28. **None** of the first 350 is induced in the quotient. Six of the 330 are. One explicit certificate is

    words 05450, 23432, 44344
    endpoints (4,−3), (−4,1), (−1,−4)
    period basis (8,−4), (5,1), index 28.

The quotient has 14 occupied sites and exactly 15 unit edges. Because all other triangular-lattice distances are at least √3, it has the required clearance.

## The rotation costs eight more lattice sites

For a threefold-symmetric cell, the three endpoints are v,Rv,R²v, where R multiplies by ω². The two period generators are (1−ω²)v and (1−ω⁴)v. Their index is exactly 3N(v), where N(x+yω)=x²+xy+y². Thus the required lower bound 27 gives N(v)≥9. Norm 9 is represented only by (3,0) up to dihedral symmetry; there is no norm 10 or 11. This follows by taking x≥y≥0 and enumerating x≤3.

For v=(3,0) the only induced five-link paths are 11055 and its reflection 55011. The former already has an unwanted contact between its site (1,2) and the rotated path's site (−2,0) translated by the period (3,3); these become (1,2) and (1,3). The reflected case fails by reflection. At norm 12 take v=(2,2) and 00012 and its two rotates. The same quotient test gives 14 sites and precisely 15 unit contacts, at index 36. Thus the first admissible asymmetric chart is strictly better than every threefold chart.

## A number-theoretic obstruction at arbitrary balanced length

Under the same threefold hypothesis, equality in the triangle bound would require N(v)=2L−1. This is necessary even before checking whether the colored lozenges or the paths can be assembled. If an odd prime p≡2 mod 3 divides x²+xy+y², it divides both x and y: otherwise one obtains a nontrivial cube root of unity modulo p. Hence every such p must occur with even valuation in 2L−1. In particular the putative equality set among L has density zero. For a finite set of these primes, the density with all valuations even is the product of p/(p+1), by CRT (multiplication by 2 is invertible). The reciprocals of primes p≡2 mod 3 diverge: as s↓1, the full prime sum diverges by the zeta Euler product, while the difference of the two residue-class sums stays bounded by the Euler product for the character mod 3 (its L-value at 1 is the positive paired series Σ_{k≥0}(1/(3k+1)−1/(3k+2))). The finite products therefore tend to zero.

More strongly, for any K there are infinitely many L with no possible period norm in [2L−1,2L−1+K−1]: impose that each consecutive integer in this interval is divisible exactly once by a different odd prime p≡2 mod 3. CRT also allows 2L−1 to be odd. For those L, threefold symmetry costs at least 3K lattice sites above the triangle bound, even before any geometric incompatibility. This does not say that general asymmetric cells miss the bound at those L.

## Reproducible complete search at L=5

```js
function exactAny(L,N){let ds=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]], paths=[[],[],[]];for(let j=0;j<3;j++){
function go(w,p){if(w.length===L){paths[j].push({w,p,x:p.at(-1)[0],y:p.at(-1)[1],last:w.at(-1)});return;}
let choices=w.length===0?[2*j]:[(w.at(-1)+5)%6,w.at(-1),(w.at(-1)+1)%6];for(let i of choices){let x=p.at(-1)[0]+ds[i][0],y=p.at(-1)[1]+ds[i][1];if(p.some(([s,t],k)=>{let dx=x-s,dy=y-t,z=dx*dx+dx*dy+dy*dy;return !z||(z===1&&k<p.length-1)}))continue;go([...w,i],[...p,[x,y]]);}}
go([],[[0,0]]);}
let mod=x=>((x%N)+N)%N,edge=(u,v)=>u<v?`${u},${v}`:`${v},${u}`, ct=0,fan=0,success=[];
for(let a of paths[0])for(let b of paths[1])if(a.last!==b.last&&a.last%2===b.last%2)for(let c of paths[2])if(c.last!==a.last&&c.last!==b.last&&c.last%2===a.last%2){fan++;let P=[a.x-b.x,a.y-b.y],Q=[a.x-c.x,a.y-c.y];if(Math.abs(P[0]*Q[1]-P[1]*Q[0])!==N)continue;ct++;let key=(x,y)=>mod(x*Q[1]-y*Q[0])*N+mod(-x*P[1]+y*P[0]),M=new Map,E=new Set;
for(let v of [a,b,c])for(let i=0;i<=L;i++){let [x,y]=v.p[i], k=key(x,y);M.set(k,[x,y]);if(i){let [u,t]=v.p[i-1];E.add(edge(key(u,t),k));}}
if(M.size!==3*L-1||E.size!==3*L)continue;
let ok=true;for(let [k,[x,y]] of M)for(let [u,v] of ds){let l=key(x+u,y+v);if(M.has(l)&&!E.has(edge(k,l)))ok=false;}
if(ok)success.push([a,b,c].map(v=>v.w.join("")));
}
return [L,N,paths.map(p=>p.length),fan,ct,success.length,success.slice(0,10)];}
console.log(exactAny(5,27));
console.log(exactAny(5,28));
```

The period-coordinate key uses the adjugate matrix modulo the claimed index. Two vectors have equal keys exactly when their difference is a period. To reproduce the norm-12 upper witness, the same quotient check can be applied directly to 00012 with both of its 120° rotates.
