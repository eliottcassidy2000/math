# Sharp third-exception gain in the upper Gilbreath half-band

For a width-P dyadic upper half-band, let D_k be the minimum raw flip count after allowing **at most** k exceptional depths. In the exact [paired-XOR chart](https://github.com/eliottcassidy2000/math/blob/54a172f7a9c5e4bdbf07e29e05f0e6f893cd71c4/research/gilbreath-upper-half-three-exception-exact-edit-frontier.md), D_k is Hamming distance off address zero to the XOR of at most k Boolean address monomials. One mismatching delayed pair costs one flip and the free background settles address zero for either target. For every P≥8,
```
D₂ − D₃ ≤ 3P/8.
```
The bound is sharp. At width 1024, a third exception can save **384** raw flips. This is a synthetic ceiling, distinct from the [511-flip second-exception ceiling](https://github.com/eliottcassidy2000/math/blob/a961375b23c37f867494e65a8f3a4c69f2729825/research/gilbreath-final-band-sharp-two-outlier-synergy.md) and from the observed prime examples.

## Reduction to the exact target

For an arbitrary tape t choose a nearest three-exception target f. The triangle inequality gives D₂(t)−D₃(t) ≤ D₂(f). Thus the sharp global increment is the largest distance of an exact three-term target from the two-term set. If f uses fewer than three terms it costs nothing. If one of the three monomials has degree at least two, delete it at cost at most P/4. If the terms are the constant and two singleton variables a,b, then 1 XOR a XOR b differs from ab only when a=b=0; this costs P/4−1 off the free address. That leaves parity of three distinct singleton variables a,b,c.

On the three-bit cube, the signed parity summed over any proper monomial support is zero, since some coordinate still varies freely. The signed sum on the support of abc is −1. The distance from parity to the zero polynomial is four. Therefore a one-term target has minimum distance three, uniquely at abc. For two distinct terms, the change from four is W(A)+W(B)−2W(A∪B), where W is zero except at the full set (value −1). This is nonnegative, even if one term is the full monomial. Removing address zero does not lower the minimum three: its unique full-cube minimizer agrees there, and larger full-cube distances drop by at most one.

On the larger address cube, fix the remaining variables. Each restriction of any at-most-two-term candidate still uses at most two terms, because monomials become zero or another monomial, with possible cancellations. There are P/8 such slices; on all but the distinguished slice no address is dropped, and on that slice the same lower bound holds. Thus abc achieves the exact distance 3P/8 on the whole cube. Its parity target has D₃=0, proving sharpness. In fact any maximizing tape must have a nearest three-exception target which is parity of three distinct address bits; the other target types cannot reach the sharp gain.

## Prime endpoint 993,913

The [two-exception census winner](https://github.com/eliottcassidy2000/math/blob/248a9471dc95ced71e66dc4362722ac178fc8f53/research/gilbreath-final-band-two-exceptions-prime-census.md) has costs **463, 437, 409, 407** for zero through three exceptions. All nine optimal triples retain the unique optimal pair (1094,1552). Their third depths are 1199, 1262, 1263, 1390, 1406, 1518, 1904, 1908, 1912. Since each mismatching pair offers two independent physical choices and the nine corrected targets are distinct off the free lane, there are exactly 9·2^407 optimal raw edit sets. The previously checked endpoint 993,893 still does better at 406 under a three-exception budget. This does not locate the global three-exception winner.

The distinction between choosing a target and then finding its physical lifts is the same one highlighted in the [first-hit shadow card](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md). Here slicing by irrelevant bits proves the small parity witness survives at every dyadic width, without treating the larger cube as genuinely three-dimensional.

## Replay

The first check exhausts monomial targets on the three-bit cube. The second adapts the prior signed-superset replay to the newer prime and records all optimal triples.

```js

function pop(x){let j=0;while(x){x&=x-1n;j++}return j}
function column(a,N){let x=0n;for(let i=0;i<N;i++)if((i&a)===a)x|=1n<<BigInt(i);return x}
function small(r,ks){
 const N=2**r,m=Array.from({length:N},(_,a)=>column(a,N));let t=0n;
 for(let i=0;i<N;i++)if(pop(BigInt(i))%2)t|=1n<<BigInt(i);
 const B=Array(ks+1).fill(Infinity), bad=B.map(()=>false),seen=B.map(()=>0);
 function go(a,S,k){
   let z=t^S,n=pop(z);
   if(n<B[k]){B[k]=n;bad[k]=false;seen[k]=0}
   if(n===B[k]){bad[k]||=!!(z&1n);seen[k]++}
   if(k<ks)for(let i=a;i<N;i++)go(i+1,S^m[i],k+1);
 }
 go(0,0n,0);
 const A=[];for(let k=0;k<=ks;k++){
   if(k===0||B[k]<A[k-1][0])A.push([B[k],bad[k]]);
   else if(B[k]===A[k-1][0])A.push([B[k],bad[k]||A[k-1][1]]);
   else A.push(A[k-1]);
 }
 return {r,A,B,seen};
}

function setup(B){
 const z=new Uint8Array(B+1),p=[];
 for(let i=2;i<=B;i++)if(!z[i]){if(i>2)p.push(i);if(i*i<=B)for(let j=i*i;j<=B;j+=i)z[j]=1;}
 return p;
}
function exact(p,q,M){
 const at=p.indexOf(q), bit=j=>((p[at-j]-p[at-j-1])>>1)&1;
 const v=Uint8Array.from({length:M},(_,j)=>bit(j)^bit(j+M));
 const W=Int32Array.from(v,(x,j)=>j?1-2*x:0);
 let base=0;for(let j=1;j<M;j++)base+=v[j];
 for(let d=1;d<M;d*=2)for(let x=0;x<M;x++)if(!(x&d))W[x]+=W[x|d];
 const best=[base,Infinity,Infinity,Infinity], n=[1,0,0,0], addresses=[[],[],[],[]];
 function rec(order,w,ary){if(w<best[order]){best[order]=w;n[order]=0;addresses[order]=ary;}if(w===best[order])n[order]++;}
 let checks=0,tall=[];
 for(let a=0;a<M;a++){const A=base+W[a];rec(1,A,[a]);
  for(let b=a+1;b<M;b++){const ab=a|b,B=A+W[b]-2*W[ab];rec(2,B,[a,b]);
   for(let c=b+1;c<M;c++){const w=B+W[c]-2*(W[a|c]+W[b|c])+4*W[ab|c];
    if(w<best[3])tall=[]; if(w<=best[3]){rec(3,w,[a,b,c]);tall.push([a+M,b+M,c+M]);}checks++;
   }
  }
 }
 const proof=addresses.map((S,i)=>{
    let w=0;for(let x=1;x<M;x++)w+=S.reduce((u,a)=>u^Number((x&a)===a),v[x]);
    if(w!==best[i])throw Error("direct verification");
    return S.map(x=>x+M);
 });
 return {q,best,n,proof,checks,tall};
}

const synthetic=small(3,3);
if(JSON.stringify(synthetic.A)!=='[[4,false],[3,false],[3,false],[0,false]]')throw Error('synthetic');
const rep=exact(setup(1000000),993913,1024);
if(String(rep.best)!=='463,437,409,407'||String(rep.n)!=='1,1,1,9'||
   rep.tall.some(S=>!S.includes(1094)||!S.includes(1552)))throw Error('endpoint');
console.log(rep);
```
