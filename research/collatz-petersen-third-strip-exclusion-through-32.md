# A third table strip blocks literal Petersen edges through 32 wraps

For the same-rail, distance-12 merger orders (m_i\equiv297) or (1227\pmod{1536}), a literal Petersen bank needs at least **33 wraps** for sufficiently large minimum order. Here an edge read must distinguish *exactly* its two named endpoints among the ten scales, at one cell. This is a computer-assisted finite exclusion, not an exclusion for mere pair-overlap graphs, nor a claim that 33 suffices.

[The rooted pair-overlap sieve](https://github.com/eliottcassidy2000/math/blob/cf9a3ceafcfa4adf5f80ee331c2bffc401477068/research/collatz-petersen-wrap-bound-rational-phase-sieve.md) labels each site by (m_i=(a_iM+d_i)/b_i) with (M) the root order, after choosing the three neighbors of the root and the ABCABC child hexagon. It allows (P<(W+1)M). Each physical strip in wrap (j) becomes a slope (	heta=ja_i/b_i) with an offset interval ([jd_i/b_i,jd_i/b_i+12j)). Distinct slopes do not meet for sufficiently large (M), uniformly over the finite rooted search. At a given slope, sort the endpoints and retain every live support of size two; each such support occurs at the left endpoint of some strip. This deliberately allows real products and ignores the cap on offsets at slope (W+1), so it is a necessary condition even before asking for an integer product in the available square. Since table orders are odd, parity differs exactly where the two quotients have different parity, which here is membership in one strip.

| Wrap cap | First-neighbor states | Pair-overlap placements, ordered hexagon | Surviving exact supports, both rails |
| --- | ---: | ---: | ---: |
| 30 | 55 | 2 | 0 |
| 31 | 68 | 22 | 0 |
| 32 | 75 | 78 | 0 |

For example, at 30 wraps use zero-based vertex numbers as in the code. The only two rooted placements differ just by rotating the child hexagon by three positions. In the first placement, strips of sites 1, 7, 8 at slope 336/11 have offset intervals, all multiplied by 11, of [1632,3744), [2193,3645), [1071,3843). Every candidate for edge 1–7 or 7–8 necessarily reads all three. The separate edge 9–4 is also hidden under a third strip. Reflection of each offset interval about 0 and translation by (12(	heta-1)) at that slope preserve the obstruction on the other rail: this is precisely the substitution (d_i\mapsto12(a_i-b_i)-d_i). Half-open interval reflection reverses the chosen endpoint convention, but a live support for finite half-open strips occurs on a positive-width interval, not only at an isolated endpoint. Replay nonetheless checks both rails separately.

The conceptual transfer to the [Gilbreath cone and wall program](https://github.com/eliottcassidy2000/math/commit/64aff7a) is to compose memberships first, then read the support of the cell. A pairwise overlap certificate can declare two paths compatible even though a third parent is present wherever either can be read. This is a finite diagnostic, not a prime-gap bound.

## Replay (Node.js)

```js
let out=[];

let total=0,surv=0,first;
const E=Array.from({length:15},(_,i)=>i<3?[0,i+1]:i<9?[1+(i-3)%3,4+i-3]:[4+i-9,4+(i-8)%6]);
function physical(z,W){
 const den=z.reduce((L,[a,b])=>L/BigInt(gcd(Number(L%BigInt(b)),b))*BigInt(b),1n);
 const y=z.map(([a,b,d])=>[BigInt(a)*(den/BigInt(b)),BigInt(d)*(den/BigInt(b))]);
 const buckets=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=W;j++){
   const t=BigInt(j)*y[i][0]; if(t>BigInt(W+1)*den)continue;
   if(!buckets.has(t))buckets.set(t,[]);
   buckets.get(t).push([BigInt(j)*y[i][1],BigInt(j)*y[i][1]+12n*BigInt(j)*den,i]);
 }
 const seen=new Set();
 for(const row of buckets.values()){
   for(const [lo] of row){
     const S=row.filter(([a,b])=>a<=lo&&lo<b).map(x=>x[2]).sort((a,b)=>a-b);
     if(S.length===2)seen.add(S.join());
   }
 }
 return E.every(x=>seen.has(x.slice().sort((a,b)=>a-b).join()));
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), frac=(a,b)=>{let g=gcd(a,b);return [a/g,b/g];}, mod=(a,n)=>(a%n+n)%n;
const L=1536,gap=12,r=297;
function inv(a,m){let [x,y,b]=[1,0,m];while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return mod(x,m)}
function go(W){
 const pq=[];for(let a=2;a<=W;a++)for(let b=1;b<a;b++){
 const t=(a-b)*r%L;if(t<b*gap||t-L> -a*gap){pq.push([a,b],[b,a]);}
 }
 const M=new Map();
 function neighbors(x){
   const key=x.join();if(M.has(key))return M.get(key);
   const [a,b,d,k,P]=x,out=new Map();
   for(const [j,i] of pq){
     if(j*a>(W+1)*b||j*a<i*b)continue;
     const [u,v]=frac(j*a,i*b);
     const lo=d*u-gap*v*a,hi=d*u+gap*b*u,rho=mod((v-u)*r,L);
     for(let h=rho+L*Math.floor((lo/a-rho)/L);h*a<hi;h+=L){
       if(h*a<=lo)continue;
       const B=v,f=((v-u)*r-h)/L;
       const z=mod(f*inv(mod(u,B),B),B);if((z-k)%gcd(P,B))continue;
       const y=[u,v,h,z,B];out.set(y.join(),y);
     }
   }
   M.set(key,out);return out;
 }
 const root=[1,1,0,0,1],v=[...neighbors(root).values()];
 const ok=(a,b)=>(a[0]!==b[0]||a[1]!==b[1])&&(a[3]-b[3])%gcd(a[4],b[4])===0;
 for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(ok(v[i],v[j]))
 for(let k=j+1;k<v.length;k++)if(ok(v[i],v[k])&&ok(v[j],v[k])){
   const h=[v[i],v[j],v[k]], base=[root,...h], S=h.map(x=>[...neighbors(x).values()].filter(v=>base.every(w=>ok(v,w))));
   if(S.some(s=>s.length<2))continue;
   const stack=[];
   function rec(d){
     if(d===6){const a=[root,...h,...stack]; total++; out.push([physical(a,W),physical(a.map(([u,v,d])=>[u,v,12*(u-v)-d]),W)]); return null;}
     for(const x of S[d%3]){
       if(d&&!neighbors(stack.at(-1)).has(x.join()))continue;
       if(d===5&&!neighbors(x).has(stack[0].join()))continue;
       if(!stack.every(y=>ok(x,y)))continue;
       stack.push(x); const z=rec(d+1);if(z)return z;stack.pop();
     }
     return null;
   }
   const z=rec(0);if(z)return [v.length,[root,...h,...z]];
 }
 return [v.length,total,out];
}

for(const [w,n] of [[30,2],[31,22],[32,78]]){
 const [v,k,a]=go(w);
 if(v!==({30:55,31:68,32:75}[w])||k!==n||a.some(x=>x.some(Boolean)))throw Error(JSON.stringify([w,v,k,a]));
 console.log(w,v,k);
}
```
