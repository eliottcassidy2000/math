# Rule 150 word-count ranks have no odd-prime defects

The [all-width rank recurrence](https://github.com/eliottcassidy2000/math/blob/e61d09b9a7e480c09298cefdfdc1e999443cf483/research/littlewood-rule150-all-width-word-count-rank.md) is unchanged over **every field of odd characteristic**. Its even/odd chart reconstruction needs only division by 2. The characteristic-two rank drop is therefore the only rank defect across primes, not one example of many prime-specific effects.

More concretely define a fixed finite sampling of times E_n. For widths 1–5 take the lists below. For n≥6, set h=ceil(n/2) and take the times 2t for t∈E_h and 2t+1 for t∈E_(h+1). There are exactly R(n) times. Let the integer evaluation lattice be spanned by the nonzero word count vectors evaluated at those times. Its cokernel is finite and **2-primary**.

| Width | Sample times | Sample columns (words in binary, padded on the left) as decimal integers | Minor determinant |
|---:|:---|:---|---:|
| 1 | 0 | 1 | 1 |
| 2 | 0,1 | 1,3 | 2 |
| 3 | 0,1,2,3 | 1,2,3,7 | 4 |
| 4 | 0,1,2,3,5 | 1,2,5,6,7 | −8 |
| 5 | 0,1,2,3,4,5,6,7,11 | 1,2,4,6,3,14,10,11,13 | 64 |

Each base lattice becomes the full integer lattice after allowing division by 2, by its displayed minor. At higher widths the chart recovery after allowing division by 2 reads both component lattices independently, so the claim follows by induction. In particular, no information is lost on these samples at any odd prime. This is an explicit finite saturation check, not an identification with an arithmetic geometric gluing object.

For **width 64**, the evaluation lattice's exact Smith exponent multiplicities at 2 are **78,46,1,7,4,2,1,1** for exponents 0 through 7, respectively. Its integral index is **2^108**. The replay eliminates modulo 512, above every observed exponent: a unit-normalized minimum-valuation pivot eliminates its column, then induction gives the truncated Smith numbers. Since no pivot vanishes and all exponents are less than nine, the exponents are exact; the all-odd-prime argument rules out missing odd factors. These Smith exponents are for the specified sampling, not a claim of an intrinsic whole-sequence integer lattice computed from every time.

```js

const base=[[],[0],[0,1],[0,1,2,3],[0,1,2,3,5],[0,1,2,3,4,5,6,7,11]], memo=new Map();
function times(n){if(n<=5)return base[n];if(memo.has(n))return memo.get(n);const h=(n+1)>>1;
 const a=[...times(h).map(t=>2*t),...times(h+1).map(t=>2*t+1)].sort((x,y)=>x-y);memo.set(n,a);return a;}
const Q=[];let X=1n;for(let t=0;t<=512;t++){Q.push(X);X^=(X<<1n)^(X<<2n);}
const MOD=512,MASK=MOD-1,TW=Array.from({length:MOD},(_,i)=>i?Math.log2(i&-i):9);
const inv=new Int16Array(MOD);for(let i=1;i<MOD;i+=2)for(let j=1;j<MOD;j+=2)if(((i*j)&MASK)===1){inv[i]=j;break;}
function calc(n){
 const T=times(n),nn=T.length,V=new Map(),m=(1n<<BigInt(n))-1n;
 for(let j=0;j<nn;j++)for(let x=Q[T[j]]<<BigInt(n-1);x;x>>=1n){const w=x&m;if(w){if(!V.has(w))V.set(w,new Uint16Array(nn));V.get(w)[j]++;}}
 const c=[...V.values()].map(x=>x.map(q=>q&MASK)),hist=Array(10).fill(0);
 for(let k=0;k<nn;k++){
  let pi=-1,pj=-1,v=9;
  search:for(let i=k;i<c.length;i++)for(let j=k;j<nn;j++)if(TW[c[i][j]]<v){pi=i;pj=j;v=TW[c[i][j]];if(v===0)break search;}
  if(pi<0){hist[9]+=nn-k;break;}
  [c[k],c[pi]]=[c[pi],c[k]];
  for(let i=k;i<c.length;i++){const u=c[i][k];c[i][k]=c[i][pj];c[i][pj]=u;}
  const x=inv[c[k][k]>>v];for(let i=k+1;i<c.length;i++){
   const s=((c[i][k]>>v)*x)&MASK;if(!s)continue;
   for(let j=k+1;j<nn;j++)c[i][j]=(c[i][j]-s*c[k][j])&MASK;
  }
  hist[v]++;
 }
 return {n,rank:nn,hist:hist.filter(Boolean).length?hist.slice(0,hist.findLastIndex(Boolean)+1):[]};
}

const z=calc(64);
if(z.hist.join()!=="78,46,1,7,4,2,1,1"||z.hist.reduce((s,x,i)=>s+i*x,0)!==108)throw Error("Smith profile");
console.log(z);

```
