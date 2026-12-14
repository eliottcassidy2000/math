# Tuned named-lag prices bound the mixed staircase after its first break

Keep all 2521 slots and the twelve marked 274177 slots. At target distance 136802−5k, count omitted 274177 slots including the free constant zero. The previous [single-price dual](https://github.com/eliottcassidy2000/math/commit/2a11ae0053cb361007f677f05c8500bd763f0190) used weights (3,1,11) on lags (8,12,28). Retuning those three weights for each budget, and counting distinct physical slots, gives stronger upper bounds farther past the first break:

| Rung | Exact cut-cost scan, old weights | Retuned upper bound |
| ---: | ---: | ---: |
| 35 | 545 | **544** |
| 40 | 616 | **613** |
| 50 | 758 | **750** |
| 75 | 1,107 | **1,085** |
| 100 | 1,449 | **1,412** |
| 150 | 2,125 | **2,046** |
| 200 | 2,787 | **2,666** |

These are necessary bounds, not deletion witnesses or claims of optimality. At rung 26 the current bracket remains **410–416**. However, any bank of 416 total omissions must include at least one slot whose lag-28 cut has weight **above 20**: even the 415 cheapest weight-20 slots cost 47,884 under secondary price 3w₈+w₁₂, but the secondary budget is only 47,872. Thus a pure minimum-weight packet search cannot attain the upper endpoint.

For each populated lag h divisible by four use the 64 named ordered pairs (i,i+h), with arithmetic modulo 64. They can have identical small replies and are cross-quotient. A slot cuts w_h of those pairs, and the combined capacity is 64(d_h−136802+5k), where d_h is the unpunctured distance. At lag 32 pairs are counted twice on both sides, harmless in a valid inequality. For nonnegative prices the sum of the m cheapest unused physical cut scores is a lower bound on the cost of m nonconstant omissions. Rotation by multiplication by four preserves every lag score and gives a 64-member orbit on each nonzero slot; its multiplicity excludes mandatory slots. The optimizer is not in the proof: the chosen integer weights and the exact orbit histogram replay suffice.

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}

const p=274177, o=128, square=new Uint8Array(p);
for(let y=0;y<p;y++)square[y*y%p]=1;
const M=Array.from({length:64},(_,i)=>bits(p,o,i+8,square));

const H=[4,8,12,16,20,24,28,32],old=new Set(B.concat([133547,135026])),seen=new Uint8Array(p),data=[];
function bit(i,k){return M[i][k>>5]>>>(k&31)&1;}
for(let k=1;k<p;k++)if(!seen[k]){
 let m=0,u=k;for(let t=0;t<64;t++,u=4*u%p){seen[u]=1;if(!old.has(u))m++;}
 const x=Array.from({length:64},(_,j)=>bit(j,k)),a=H.map(h=>x.reduce((s,v,i)=>s+(v^x[(i+h)&63]),0));
 data.push([m,a]);
}
const delta=H.map(h=>M[0].reduce((s,u,i)=>s+pop(u^M[h][i]),0)-136802);
function bound(k,w){
 const C=64*w.reduce((s,x,i)=>s+x*(delta[i]+5*k),0);const hist=new Uint32Array(64*w.reduce((a,b)=>a+b,0)+1);
 for(const [m,x] of data){let s=0;for(let i=0;i<8;i++)s+=w[i]*x[i];hist[s]+=m;}
 let spend=C,m=0;
 for(let i=0;i<hist.length;i++)if(hist[i]){const n=i?Math.min(hist[i],Math.floor(spend/i)):hist[i];m+=n;spend-=n*i;if(n<hist[i])break;}
 return {bound:m+1,spend,C};
}

const table=[[35,[0,3,1,0,0,0,7,0],544],[40,[0,3,1,0,0,0,7,0],613],[50,[0,3,1,0,0,0,7,0],750],[75,[0,3,3,0,0,0,9,0],1085],[100,[0,5,4,0,0,0,11,0],1412],[150,[0,5,5,0,0,0,10,0],2046],[200,[0,5,5,0,0,0,7,0],2666]];
const oldW=[0,3,1,0,0,0,11,0];
for(const [k,w,b] of table)if(bound(k,w).bound!==b)throw Error("dual certificate");
if(String(delta)!=="254,46,90,258,232,610,0,374")throw Error("lags");
const scores=[];
for(const [m,r] of data)if(r[6]===20)for(let i=0;i<m;i++)scores.push(3*r[1]+r[2]);
scores.sort((a,b)=>a-b);
if(scores.slice(0,415).reduce((a,b)=>a+b,0)!==47884)throw Error("rung26 light layer");
console.log(table.map(([k,w,b])=>[k,bound(k,oldW).bound,b]));

```
