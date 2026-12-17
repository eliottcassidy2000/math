# A sliding-rank anchor halves the prime-2 parity certificate

The [2,048 parity-budget theorem](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md) uses a single joint rank condition on 2P columns to cover all endpoint alignments. It is enough to verify full rank in each **consecutive window of P columns**. An endpoint picks exactly one such window before applying the within-row difference operator. Thus these smaller rank certificates give the same all-future bound, using actual primes only through **72,081,773**, rather than 149,757,877.

Let b be the parity of the half-gaps starting at 3, P a power of two, and H the number of rows. Put V_j=(b_(qP+j)) for 0≤q<H and 0≤j≤2P−2. Check the rank r_s of V_s,...,V_(s+P−1) for all 0≤s<P. Then at ending index n≥(H+1)P the number of odd entries at depths t and greater on the actual right edge is at least r_s−t, with s≡n−t−(P−1) mod P. Indeed the within-row t-th difference is a P-by-(P−t) matrix with rank P−t, so multiplying lowers rank by at most t. The inverse-Pascal factorization and Lucas separation from the earlier proof bound that rank by the number of odd edge entries in the tail. No primality assumption is needed for the algebra, but the certificate uses the genuine prime half-gap prefix.

```text
P       H       certified half-gaps    last prime     minimum rank
128     136     17536                  194581         128
256     264     67840                  853049         256
512     527     270336                 3805183        512
1024    1039    1064960                16563409       1024
2048    2066    4233216                72081773       2048
```

The 2048 anchor with only H=2056 already gives rank 2048 at 2037 offsets, and precisely 11 offsets lose one, yielding 2047−t throughout from 71,710,559. Neither statement supplies a uniform bound on hot drivers outside the fence, or on the size of every subsequent next gap.

## Exact replay

Rather than rebuild each elimination independently, a segment tree freezes each column over exactly the range of alignments that use it. Descending the tree adds active columns to a binary basis and rolling back removes only pivots installed at that node. Earlier pivots are never mutated.

```js
function anchor(P,k){
const H=P+k,N=(H+1)*P,X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>>4)+1),b=new Uint8Array(N);
const hit=x=>z[x>>>4]&(1<<((x>>>1)&7));for(let p=3;p*p<=X;p+=2)if(!hit(p))for(let j=p*p;j<=X;j+=2*p)z[j>>>4]|=1<<((j>>>1)&7);
let n=0,prev=3;for(let p=5;p<=X&&n<N;p+=2)if(!hit(p)){b[n++]=(p-prev)>>1&1;prev=p;}if(n<N)throw Error(n);
const V=Array.from({length:2*P-1},(_,j)=>{let w="";for(let i=H-1;i>=0;i--)w+=b[i*P+j];return BigInt("0b"+w);});
let ranks=[], tree=Array.from({length:4*P},()=>[]);
for(let j=0;j<2*P-1;j++){const l=Math.max(0,j-P+1),r=Math.min(P-1,j);function add(t,x,y){if(l<=x&&y<=r){tree[t].push(j);return;}let a=(x+y)>>1;if(l<=a)add(2*t,x,a);if(r>a)add(2*t+1,a+1,y);}add(1,0,P-1);}
const D=Array(H).fill(0n);
function walk(t,l,r,rank){const marks=[];for(const j of tree[t]){let x=V[j];while(x){const i=x.toString(16);const m=4*(i.length-1)+31-Math.clz32(parseInt(i[0],16));if(D[m])x^=D[m];else{D[m]=x;marks.push(m);rank++;break;}}}if(l===r)ranks[l]=rank;else{let mid=(l+r)>>1;walk(2*t,l,mid,rank);walk(2*t+1,mid+1,r,rank);}for(const m of marks)D[m]=0n;}
walk(1,0,P-1,0);return {P,H,N,prev,hist:ranks.reduce((a,b)=>(a[b]=(a[b]??0)+1,a),{}),ranks};
}
for(const [p,k,last] of [[128,8,194581],[256,8,853049],[512,15,3805183],
                         [1024,15,16563409],[2048,18,72081773]]){
 const r=anchor(p,k);
 if(r.prev!==last||r.hist[p]!==p)throw Error(JSON.stringify(r));
}
const r=anchor(2048,8);
if(r.prev!==71710559||r.hist[2047]!==11||r.hist[2048]!==2037)throw Error("narrow anchor");
```

The distinction is the same one seen in the signed read models: global independence of everything that could be read is stronger than necessary. What has to be independent is the bank that can be read **together at one physical alignment**. Here this cuts the actual prime prefix without relaxing the all-endpoint guarantee.
