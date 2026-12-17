# A dyadic difference anchor puts 16,055 odd drivers beyond depth 8,388,608

For **every** right edge in the genuine prime-2 triangle whose odd endpoint is at or above **150,183,433**, the half-gap drivers at depths **8,388,608 and later** include at least **16,055 odd entries**. At depths 8,404,992 and later the guaranteed count is still 7,936. Thus any driver strictly above depth 8,388,608 (that is, with smaller depth index) of height at most 16,056 cannot dominate in the [rooted gap-hole test](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md). The proof works for **arbitrary positive-integer completions** of the finite prime prefix as well. It neither bounds the actual next gap nor handles every possible driver.

## Take the aligned weight after a high dyadic difference

Let b_i be the parity of the initial half-gap sequence, starting at (5−3)/2, and put Δ=1+E over F₂. For D a power of two, by Frobenius,

    (Δ^D b)_i = b_i + b_(i+D).

The row-D parity across all future endpoints is therefore the difference of two **fixed** prime-parity slices on the anchored prefix. The right edge of the difference triangle on Δ^D b, ending at index n−D, has parities exactly c_(D+j)(n), j≥0: applying Δ^j to row D is Δ^(D+j). This is valid even though the integer signs discarded on reduction are different for different completions.

Now apply the [aligned Pascal weight anchor](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) to the first 2P−1 bits of the **row-D difference**, with P=32,768. For each later endpoint its reversed anchored prefix contains a full aligned P-block. Low-digit Pascal inversion turns the observations in that block into one XOR per low depth residue, each of the form XOR_(v⊆q) c_(D+vP+u)(n). Distinct low residues use disjoint driver indices. Hence a nonzero transformed bit at u≥t costs one odd driver at depth at least D+t. The minimum weight of those bits over all P possible aligned starts is the promised uniform count. No approximation of the parity process by random bits enters the proof.

## Three verified anchors

Columns on the right give minimum odd counts at depths at least D+t, for the indicated t. The endpoint in each row is the last prime needed for that row's certificate.

| D | last prime | t=0 | t=16,384 | t=28,672 |
|---:|---:|---:|---:|---:|
| 1,048,576 | 17,379,983 | 16,026 | 7,941 | 1,925 |
| 4,194,304 | 72,560,771 | 16,027 | 7,936 | 1,926 |
| 8,388,608 | 150,183,433 | 16,055 | 7,936 | 1,898 |

The same certificates show that many distinct residue classes modulo P are occupied by odd drivers in these tails. The [block-projection rank fence](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md) discarded high-digit directions within one original matrix; here a dyadic difference removes the first D driver depths outright before using a weight anchor. The method buys deep mass, not a height bound on individual drivers.

## Replay

The only arithmetic inputs are the packed prime sieve and a length-2P−1 XOR window on b. Sliding low Newton coefficients are checked against direct transforms at regular checkpoints.

```js
function anchor2(Ds,P){
 const D=Math.max(...Ds),N=D+2*P-1, X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>4)+1),b=new Uint8Array(N);
 const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 let n=0,last=3;const at=new Map(Ds.map(d=>[d+2*P-1,d])),ends={};
 for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;if(at.has(n))ends[at.get(n)]=p;}
 if(n!==N)throw Error("cap");
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const tr=u=>{for(let d=1;d<u.length;d*=2)for(let j=0;j<u.length;j++)if(j&d)u[j]^=u[j^d];return u;};
 const out=[];
 for(const d of Ds){
  const g=Uint8Array.from({length:2*P-1},(_,i)=>b[2*P-2-i]^b[d+2*P-2-i]);
  const A=tr(g.slice(0,P)),W=new Uint32Array(P/32);A.forEach((x,i)=>W[i>>>5]|=x<<(i&31));
  const cuts=[0, P/2, 7*P/8], opts=cuts.map(()=>[Infinity,-1]);
  for(let s=0;s<P;s++){
   let v=0;for(let i=W.length-1;i>=0;i--){v+=pop(W[i]);for(let j=0;j<cuts.length;j++)if(i*32===cuts[j]&&v<opts[j][0])opts[j]=[v,s];}
   if(s%4093===0||s===P-1){const u=tr(g.slice(s,s+P));for(let i=0;i<P;i++)if(u[i]!==((W[i>>>5]>>>(i&31))&1))throw Error("sliding");}
   if(s===P-1)break;
   const hi=((W.at(-1)>>>31)^g[s]^g[s+P])&1;
   for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>1)|(W[i+1]<<31);
   W[W.length-1]=((W.at(-1)^(W.at(-1)>>>1))&0x7fffffff)|(hi<<31);
  }
  out.push({D:d,P,N:d+2*P-1,prime:ends[d],cuts,opts});
 }
 return out;
}
const got=anchor2([1<<20,1<<22,1<<23],32768);
const want=[{"D":1048576,"P":32768,"N":1114111,"prime":17379983,"cuts":[0,16384,28672],"opts":[[16026,25446],[7941,18311],[1925,23833]]},{"D":4194304,"P":32768,"N":4259839,"prime":72560771,"cuts":[0,16384,28672],"opts":[[16027,12443],[7936,26432],[1926,26432]]},{"D":8388608,"P":32768,"N":8454143,"prime":150183433,"cuts":[0,16384,28672],"opts":[[16055,5883],[7936,31929],[1898,25506]]}];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
```
