# All 36 nearest F128 palettes first admit Boolean degree eight

Among the [36 globally optimal pinned radial palettes over F128](https://github.com/eliottcassidy2000/math/blob/2e7812fef74fdbf6d5c6b6aaf9cf8397edc64a4c/research/littlewood-project11-radial-f128-exact-global-repair.md), each has a 7,525-edit repair of Boolean quotient degree **8**, but none has such a repair of degree at most 7. By [odd-clock averaging](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f703a0f735d6a707f6bab150f6bf45e92e6e0567/research/weil-project11-radial-nearest-averaging-and-clockless-census.md), even dropping Frobenius cannot lower this minimum for a nearest repair. The enumerated multiplicities below are for Frobenius-compatible repairs only, and count ordered palette/repair pairs.

| Maximum Boolean degree | Fraction of nearest invariant repairs, for each optimum palette |
|---:|---:|
| 7 | 0 |
| 8 | 2^(-82) |
| 9 | 2^(-26) |
| 10 or 11 | 1/4 |
| 12 | 1 |

In particular there are **6,968,154,941,030,400** ordered pairs at degree eight. The 36 palettes have free binary variable counts 120,126,130,131 with multiplicities 6,12,12,6. Subtracting 82 from those exponents gives the degree-eight count; at that degree every surviving witness has exact degree eight.

## Certificate

The quotient by the two named unit translations has twelve binary coordinates. Use the even representative in each field coordinate to impose the binary pins, and group its 4096 points into 586 squaring orbits, including the pinned one. On a square a nearest repair must choose one majority corrected label. The majority label set has size one, two, or four, so it is a point, affine line, or affine plane over F2. Pick a base value at each orbit and use one or two free bits for that orbit's direction space.

A Boolean function on twelve variables has degree at most d iff its binary inner products with every squarefree monomial of degree at most 11−d vanish. For completeness, pairing with such a monomial v gives the sum of all coefficients of monomials containing the complement of its support: all other products sum to zero over the cube. These conditions are equivalent by descending inclusion to vanishing of the coefficients above d.

Compute these low-degree tests as binary columns on the 586 orbits by XOR over each orbit. Attach a copy to each output bit. A free bit translating an allowed label by direction (a,b) contributes the orbit column in the first block if a=1 and in the second if b=1. This gives one binary affine system for all nearest repairs of degree at most d. Its ranks at d=8,9,10,11 are 82,26,2,2 for **each** palette, and every one of those systems is consistent. At d=7 the direction columns have rank equal to their number and the right side is outside their span. A direct Möbius transform verifies the degree of one reconstructed witness for each consistent system.

The first half of the replay uses the earlier global Walsh pruning to generate all 36 palettes, not just a sample of favorable ones. The second half tests all their affine majority sets. Keeping all test monomials makes the replay independent of a chosen invariant normal basis, though the ranks also match the [general invariant-degree series](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bb6193bf5f6a03b43107a3cd4560486136a17455/research/hardy-project11-radial-repair-invariant-degree-series.md). These are nearest finite point repairs, not an arithmetic descent or a bound on non-nearest alternatives.

## Replay
```js
const q=128,M=18,N=1<<(M-2),S=q*q/4;
function mul(a,b){let s=0;for(;b;b>>=1){if(b&1)s^=a;a<<=1;if(a&128)a^=131;}return s;}
const pow=(a,b)=>{let v=1;for(;b;b>>=1,a=mul(a,a))if(b&1)v=mul(v,a);return v};
const R=new Int8Array(q).fill(-1);R[0]=M+1;R[1]=M+3;const names=[];
for(let i=2;i<q;i++)if(R[i]<0){let z=i;const j=names.length;names.push(i);do{R[z]=j;z=mul(z,z);}while(z!==i);}
const inv=Array.from({length:q},(_,i)=>i?pow(i,q-2):0),F=Array.from({length:3},()=>new Int32Array(N));
const pop=x=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
 let r=0,c=0;for(let d=0;d<4;d++){const a=x^(d&1),b=y^(d>>1),j=a?R[mul(b,inv[a])]:b?M+2:M;if(j<M)r^=1<<j;else c^=j-M;}
 const z=(r&(N-1))^((r>>(M-2)&1)?N-1:0);
 for(let k=1;k<=3;k++)F[k-1][z]+=(pop(c&k)&1)?-1:1;
}
for(const f of F)for(let s=1;s<N;s*=2)for(let i=0;i<N;i+=2*s)for(let j=i;j<i+s;j++){let a=f[j],b=f[j+s];f[j]=a+b;f[j+s]=a-b;}

const Nmax=-1;let Emax=0;for(let a=1;a<=18;a+=2)for(let b=1;b<=18-a;b+=2)for(let c=1;c<=18-a-b;c+=2){const d=18-a-b-c;if(d<1||!(d&1))continue;const A=[a,b,c,d].map((k,i)=>7*k+(i>0?1:0));let e=3-3*A[0];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e+=A[i]*A[j];Emax=Math.max(Emax,e);}
if(Emax!==6096)throw Error("pair cap");
const order=Array.from({length:N},(_,x)=>x).sort((a,b)=>F[1][a]-F[1][b]);
const min3=Math.min(...F[2]), base=q*q-(3*S+Emax)/2;
let best=7525, checked=0,legal=0,near=0,count=0, shiftCount=0,witness=[];
const lift=x=>x|((pop(x)&1)*N);
for(let a=0;a<N;a++){
 const x=lift(a),cx=pop(x);
 for(const b of order){let sum=F[0][a]+F[1][b];if((S+sum+min3)/4>2*(best-base))break;checked++;
  const z=(S+sum+F[2][a^b])/4;if(z>2*(best-base))continue;near++;
  const y=lift(b),c=pop(x&y);if(!(c&1))continue;legal++;
  const k=[M-cx-pop(y)+c,cx-c,pop(y)-c,c];if(k.some(v=>!(v&1)))throw Error("parity");
  const lo=Math.min(...k), votes=k.map(v=>7*v), V2=votes.reduce((s,x)=>s+x*x,0);
  const E=3+(q+1)**2/2-(V2+2*(q-2)+3)/2-2*7*lo;
  const d=q*q-(3*S+E-z)/2;
  if(d<best){best=d;count=0;shiftCount=0;witness=[];}
  if(d===best){count++;shiftCount+=k.filter(v=>v===lo).length;if(witness.length<36){const palette=names.map((_,j)=>(x>>j&1)^((y>>j&1)<<1)), shift=k.indexOf(lo);witness.push({a,b,shift,k,z,E,palette:palette.map(c=>c^shift)});}}
 }
}
const A=4096,order2=[],seen2=new Uint8Array(A);
const fr=z=>((mul((z&63)<<1,(z&63)<<1)>>1)|((mul((z>>6)<<1,(z>>6)<<1)>>1)<<6));
for(let z=0;z<A;z++)if(!seen2[z]){let i=z,o=[];do{seen2[i]=1;o.push(i);i=fr(i);}while(i!==z);order2.push(o);}
if(order2.length!==586||order2[0].length!==1)throw Error("orbit");
function majority(p,z){
 const x=(z&63)<<1,y=(z>>6)<<1,c=[0,0,0,0];
 for(let d=0;d<4;d++){let a=x^(d&1),b=y^(d>>1),j=a?R[mul(b,inv[a])]:b?M+2:M;c[(j<M?p[j]:j-M)^d]++;}
 const h=Math.max(...c);return [0,1,2,3].filter(k=>c[k]===h);
}
const maps=witness.map(w=>order2.map(o=>majority(w.palette,o[0])));
function top(d){
 const P=Array.from({length:A},(_,x)=>x).filter(x=>pop(x)<=11-d),L=BigInt(P.length);
 const Q=order2.map(o=>{let v=0n;for(let i=0;i<P.length;i++){let p=P[i],c=0;for(const z of o)if((p&z)===p)c^=1;if(c)v|=1n<<BigInt(i);}return v;});
 const mask=(v,x)=>((x&1)?v:0n)^((x&2)?v<<L:0n);
 const result=[];
 for(const m of maps){
 let rhs=0n,cols=[];
 for(let i=0;i<m.length;i++){const t=m[i];rhs^=mask(Q[i],t[0]);if(t.length===2)cols.push([mask(Q[i],t[0]^t[1]),i,t[0]^t[1]]);if(t.length===4)cols.push([mask(Q[i],1),i,1],[mask(Q[i],2),i,2]);}
 const free=cols.length,B=[],A=[];let rank=0;
 for(let i=0;i<cols.length;i++){let v=cols[i][0],a=1n<<BigInt(i);
  while(v){let b=v.toString(2).length-1;if(B[b]){v^=B[b];a^=A[b];}else{B[b]=v;A[b]=a;rank++;break;}}}
 let w=0n;while(rhs){let b=rhs.toString(2).length-1;if(!B[b])break;rhs^=B[b];w^=A[b];}
 if(rhs){result.push([free,rank,false]);continue;}
 const V=m.map(t=>t[0]);for(let j=0;j<free;j++)if(w>>BigInt(j)&1n){const [,i,a]=cols[j];V[i]^=a;}
 let H=new Uint8Array(4096);V.forEach((v,j)=>order2[j].forEach(x=>H[x]=v));
 for(let j=0;j<12;j++)for(let x=0;x<4096;x++)if(x>>j&1)H[x]^=H[x^(1<<j)];
 const actual=H.reduce((v,s,x)=>s?Math.max(v,pop(x)):v,0);
 if(actual>d)throw Error("direct degree");
 result.push([free,rank,actual]);
 }
 return {d,hist:result.reduce((o,[f,r,d])=>{const k=[f,r,d].join(":");o[k]=(o[k]??0)+1;return o;},{}),count:result.filter(z=>z[2]!==false).length};
}
const z=[7,8,9,10,11,12].map(top);
const expected=["0","6968154941030400","502108479934150239499084785254400","8423982423286904344527877244526683750400","8423982423286904344527877244526683750400","33695929693147617378111508978106735001600"];
for(let i=0;i<z.length;i++){
 let n=0n;for(const [k,c] of Object.entries(z[i].hist)){const [f,r,v]=k.split(":");if(v!=="false")n+=BigInt(c)*(1n<<BigInt(+f-+r));}
 if(String(n)!==expected[i]||z[i].count!==(i?36:0))throw Error("multiplicity");
 console.log(z[i],String(n));
}
```

## The sharp staged route forces top degree in the middle

Keep total length 7,525 and the final endpoint at degree eight. The [sharp first-stage budgets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9e5b1571ac8e052a5df861421299a0b20b7fb1f5/research/gauss-project11-f128-global-repair-degree-and-staging.md) are 7,217 for one named direction and 7,273 in the worst direction. We obtain the following additional threshold when the **intermediate** map must have Boolean degree at most 12 on its 13-bit one-translation quotient:
```
named direction:   7217 -> 7231
unknown direction: 7273 -> 7273
```
At the original named cap 7,217 the two eligible palettes both force a middle map of degree 13, irrespective of which nearest endpoint is chosen. Each allows exactly 2^38 degree-eight endpoints, and the middle map at this sharp budget is unique for a fixed endpoint. Thus a fixed named direction has 2^39 ordered (palette, middle, endpoint) choices of final degree eight at cap 7,217.

Here is the two-bit test. With one final majority value c, a bad matching edge has forced middle corrected label c on a geodesic; a good matching edge keeps its original corrected label unless it is advanced early to c. At minimum early cost no such good edge is advanced. For the top Boolean coefficient, sum its middle correction labels over the 13-bit quotient. On each square pick the two matching-edge representatives by setting the higher binary bit of the named direction to zero, a linear quotient section. If the representative's binary displacement is a, its actual label equals its corrected label plus a. The top coefficient is this XOR, accumulated over all squares.

For the five possible occupancy partitions, the minimum-stage XOR and the list of optional changes to it are independent of the chosen majority label. In 1+1+1+1 the two bad-edge labels cancel; in 2+2 either both edges are bad and cancel or the two good edges permit one optional advance whose change is their XOR. The other three partitions have unique majority. Thus sweeping over each Frobenius square orbit gives a two-bit min-plus problem, with each optional advance costing twice the orbit size. At cap 7,217 the two palettes have nonzero top XORs 3 and 2 in field basis convention, respectively. Each can cancel it with one 14-edit orbit advance; no smaller increase is possible, and no other palette gives a reduced cap of 7,231. In the adversarial case six palettes keep the original 7,273 cap with the top term canceled in all directions. Since the test is independent of the final choice, any degree-eight endpoint of those palettes works for all directions while the intermediate map adapts. Lower middle degrees are not certified by this calculation.

Append the following to the replay above for the staged thresholds:
```js
const stage=witness.map((w,k)=>{
 let c=[0,0,0],p=w.palette;
 for(let i=0;i<order2.length;i++){
  const o=order2[i], z=o[0],x=(z&63)<<1,y=(z>>6)<<1,v=[];
  for(let d=0;d<4;d++){const a=x^(d&1),b=y^(d>>1),j=a?R[mul(b,inv[a])]:b?M+2:M;v.push((j<M?p[j]:j-M)^d);}
  for(let d=1;d<4;d++){
   const vs=maps[k][i].map(h=>{let j=0;for(let a=0;a<4;a++)if(a<(a^d)&&v[a]!==v[a^d])j+=(v[a]!==h)+(v[a^d]!==h);return j;});
   if(vs.some(x=>x!==vs[0]))throw Error("majority-dependent minimum");
   c[d-1]+=vs[0]*o.length;
  }
 }
 return c;
});
const degree8=top(8),N8=maps.map(m=>1n<<BigInt(m.reduce((s,t)=>s+Math.log2(t.length),0)-82));
const ka=Math.min(...stage.map(c=>c[0])),adv=Math.min(...stage.map(c=>Math.max(...c)));
const counts={}, nfix=0n,nadv=0n;
const stats=[0n,0n];let goodKnown=0,goodAdv=0;
for(let i=0;i<stage.length;i++){const k=stage[i].slice().sort((a,b)=>a-b).join(":");let z=counts[k]??{n:0,exp:[]};z.n++;z.exp.push(N8[i].toString(2).length-1);counts[k]=z;
 if(stage[i][0]===ka){stats[0]+=N8[i];goodKnown++;}
 if(Math.max(...stage[i])===adv){stats[1]+=N8[i];goodAdv++;}
}

const A10=[];
for(let i=0;i<witness.length;i++){
 const p=witness[i].palette, rec=[];
 for(let d=1;d<=3;d++){
  let top=0,options=[0,0,0,0],dp=[0,Infinity,Infinity,Infinity];
  for(let k=0;k<order2.length;k++){
   const o=order2[k],z=o[0],x=(z&63)<<1,y=(z>>6)<<1,v=[];
   for(let j=0;j<4;j++){const a=x^(j&1),b=y^(j>>1),ell=a?R[mul(b,inv[a])]:b?M+2:M;v.push((ell<M?p[ell]:ell-M)^j);}
   const W=maps[i][k],G=[];
   for(const c of W){let z=0,opts=[];for(let a=0;a<4;a++)if(a<(a^d)){const b=a^d;if(v[a]===v[b]){z^=v[a]^a;if(v[a]!==c)opts.push(v[a]^c);}else z^=c^a;}G.push({z,opts});}
   if(G.some(e=>e.z!==G[0].z||String(e.opts.sort())!==String(G[0].opts.sort())))throw Error("mode");
   if(o.length%2)top^=G[0].z;
   for(const a of G[0].opts){options[a]++;const old=dp;dp=old.map((x,k)=>Math.min(x,old[k^a]+2*o.length));}
  }
  rec.push({top,options,base:stage[i][d-1],reduced:stage[i][d-1]+dp[top]});
 }
 A10.push(rec);
}
const f=Math.min(...A10.map(x=>x[0].reduced)),g=Math.min(...A10.map(x=>Math.max(...x.map(m=>m.reduced))));
if(f!==7231||g!==7273||A10.filter(x=>x[0].reduced===f).length!==2||A10.filter(x=>Math.max(...x.map(y=>y.reduced))===g).length!==6)throw Error("stage");
console.log(f,g,A10.flatMap((x,i)=>x[0].base===7217?[[i,x[0]]]:[]),stats.map(String));
```
