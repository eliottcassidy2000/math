# Two ragged Pascal boundaries raise the permanent parity floor to 45,576

The actual prime prefix through **1,742,539** forces at least **45,576 odd half-gap drivers** on every later right edge, up from **39,940** on the identical anchor with just the seven complete blocks and right fragment. The guaranteed rooted half-gap ceiling is at least **45,577**. On the early prefix through **180,511**, the same change raises the bound from **4,964** to **5,593**. In both cases the bound survives arbitrary positive half-gap completions.

## Use both incomplete boundary blocks

Let P be the low-digit period and take an anchored reversed word of length 8P−1. For each endpoint it contains seven wholly aligned P-blocks and two fragments of lengths s and P−1−s. These are, respectively, a known suffix of the preceding block and a known prefix of the following block. Use the shared high-address mask calculation from the [seven-block proof](https://github.com/eliottcassidy2000/math/blob/e41b0f1a1160f4bb123c8d9e387f634159504cad/research/hardy-gilbreath-multiblock-pascal-tail-mass.md) with a period of 16 for the eight or nine observed rows. On the right, as in the [ragged eighth-block calculation](https://github.com/eliottcassidy2000/math/blob/2191821bdbdb64878ee66f3b10e8dc7b168e8e91/research/gilbreath-ragged-eighth-pascal-block-permanent-anchor.md), any low address below the known prefix length reads only known raw bits, so it supplies one extra exact observed row.

On the left, we cannot assign an extra observed transformed bit per lane: the transform at every address uses raw address zero, which may be absent. Instead introduce the whole unknown transformed left row z. For any fixed endpoint phase and low address u, the high-digit XOR table gives two costs w_u(0), w_u(1) for the two possible values of z_u, incorporating all full blocks and any available right-fragment bit. Different low lanes still receive disjoint drivers, so their costs can be added when z is fixed.

To impose the left fragment globally, put zeros in the unobserved raw prefix of the left block and transform once, giving z0. The actual transformed row belongs to z0+K_(P−s), where K_j is the span of the first j columns of the Pascal transform. This is exactly the code family in [Fermat's weighted dyadic recursion](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md). Minimize the summed cost over this affine code with that recursion. This uses every anchored bit while permitting the same relaxation of which high column masks can be simultaneously realized as in the complete-block proof. When s=0 the left row is entirely free, which also covers the initial endpoint if there is no physical preceding block.

The replay minimizes over all actual low offsets and all high phases. It may discard a phase only when the cost obtained by ignoring the left constraint is already no smaller than the best known value. It checks the sliding Pascal update against direct transforms at sampled offsets. The resulting certificate is permanent under arbitrary integral half-gap continuation, but only a lower bound on the safe entrance ceiling. It neither upper-bounds the actual next gap nor independently protects every deeper driver.

## Exact JavaScript replay

The small calculation was run with both direct transforms at every offset and with the sliding update. The larger version uses the optimized phase pruning below. The parameter J here is six, so the seven complete rows are indexed 0 through J. The histogram prunes only on a lower bound and the depth cutoff in this replay is zero.

```js
function pas(a){for(let b=1;b<a.length;b*=2)for(let i=0;i<a.length;i++)if(i&b)a[i]^=a[i-b];}
function cost(c0,c1,j){
 if(j===c0.length)return c0.reduce((a,b,i)=>a+Math.min(b,c1[i]),0);
 if(!j)return c0.reduce((a,b)=>a+b,0);
 let n=c0.length,h=n/2,o=new Int32Array(h),p=new Int32Array(h);
 if(j<=h){for(let i=0;i<h;i++){o[i]=c0[i]+c0[i+h];p[i]=c1[i]+c1[i+h];}}
 else{for(let i=0;i<h;i++){o[i]=Math.min(c0[i]+c0[i+h],c1[i]+c1[i+h]);p[i]=Math.min(c0[i]+c1[i+h],c1[i]+c0[i+h]);}}
 return cost(o,p,j<=h?j:j-h);
}

function both(P,J,Q,anchor=4*P,limit=500000,force=false){
 const sieve=new Uint8Array(limit+1),p=[];
 for(let t=2;t*t<=limit;t++)if(!sieve[t])for(let i=t*t;i<=limit;i+=t)sieve[i]=1;
 for(let t=3;t<=limit&&p.length<2*anchor;t+=2)if(!sieve[t])p.push(t);
 if(p.length!==2*anchor)throw Error("raise sieve");
 const g=p.slice(1).map((x,i)=>((x-p[i])/2)&1).reverse();
 const nstates=1<<J;
 if(J*P+P-1>g.length)throw Error("anchor too short");
 function tables(J){const nstates=1<<J; const C=[];
 for(let h=0;h<Q;h++){
   const left=(1<<Math.min(J,Q-h))-1,right=(nstates-1)^left;
   const pats=Array.from({length:Q},(_,v)=>{
     let x=0;for(let i=0;i<J;i++)if((((h+i)%Q)&v)===v)x|=1<<i;return x;
   });
   const D=Array.from({length:Q+1},(_,skip)=>{
     const d=new Uint8Array(nstates).fill(100);d[0]=0;
     const opts=[...new Set([...pats,...pats.map(u=>u&left),...pats.map(u=>u&right)])];
     for(const u of opts){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],1+e[i^u]);}
     for(const u of pats.slice(0,skip)){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],e[i^u]);}
     return d;
   });C.push(D);
 }
 return C;}
 const C=tables(J), E=tables(J+1);


 const L=tables(J+2).map(d=>d[0]), R=tables(J+3).map(d=>d[0]);
 const a=new Uint16Array(P), c=new Uint16Array(P);
 function read(s){
   const b=new Uint16Array(P), z=new Uint16Array(P);
   for(let i=P-s;i<P;i++)z[i]=g[i-(P-s)];
   for(let j=0;j<=J;j++)for(let i=0;i<P;i++)b[i]|=(g[s+j*P+i]??0)<<j;
   pas(b);pas(z);return [b,z];
 }
 function step(x,tip){
   const w=new Uint32Array(x.buffer);
   for(let i=0;i<w.length-1;i++)w[i]^=(w[i]>>>16)|(w[i+1]<<16);
   let i=w.length-1;w[i]=((w[i]^(w[i]>>>16))&65535)|(tip<<16);
 }
 const n=1<<(J+1), H=new Uint32Array(n), I=new Uint32Array(2*n);
 const pl=L.map(d=>Array.from({length:n},(_,j)=>Math.min(d[2*j],d[2*j+1])));
 const pr=R.map(d=>Array.from({length:2*n},(_,j)=>Math.min(d[2*j],d[2*j+1])));
 const o=new Int32Array(P),p0=new Int32Array(P);
 const best=[Infinity,-1,-1]; let used=0;
 const [b,z]=read(0);a.set(b);c.set(z);
 for(let s=0;s<P;s++){
   if(s%1009===0||s===P-1||force){const [bb,zz]=read(s);if(bb.some((v,i)=>v!==a[i]||zz[i]!==c[i]))throw Error("bad slide "+s);}
   const lim=Math.min(P,g.length-s-(J+1)*P);
   H.fill(0);I.fill(0);
   for(let i=0;i<lim;i++)I[a[i]]++;
   for(let i=lim;i<P;i++)H[a[i]&(n-1)]++;
   for(let h=0;h<Q;h++){
     let lb=0;for(let i=1;i<n;i++)lb+=pl[h][i]*H[i];
     for(let i=1;i<2*n;i++)lb+=pr[h][i]*I[i];
     if(lb>=best[0])continue;
     const l=L[h],r=R[h];
     for(let i=0;i<P;i++){
       const y=((i<lim?a[i]:a[i]&(n-1))<<1)|c[i];
       const d=i<lim?r:l;
       o[i]=d[y];p0[i]=d[y^1];
     }
     used++; const v=cost(o,p0,P-s);if(v<best[0])best.splice(0,3,v,s,h);
   }
   if(s===P-1)break;
   let tip=a[P-1];for(let j=0;j<=J;j++)tip^=(g[s+j*P]^g[s+(j+1)*P])<<j;
   step(a,tip);step(c,c[P-1]^g[s]);
 }
 return {P,J,Q,prime:p.at(-1),best,used};
}
for(const [P,limit,want,last] of [
 [2048,200000,[5593,712,10],180511],
 [16384,2000000,[45576,5788,10],1742539]
]){
 const r=both(P,6,16,4*P,limit);
 if (r.prime!==last || r.best.join()!==want.join()) throw Error(JSON.stringify(r));
}
```
