# Exact six-head multipliers for every large-prime fringe pattern

The [single-fringe example at 113](https://github.com/eliottcassidy2000/math/blob/f9ccf8365be648ea329bdde8a47906ca9148cbde/research/gilbreath-general-constant-tail-fringe-factor-two-not-universal.md) needs six multiples. The [twin-prime example](https://github.com/eliottcassidy2000/abstract-structures/blob/6e8ed190d0a63fadd0329b5fe8895801465d5a70/abstract-concepts/constant-tail-two-prime-fringe-sharp-nine-multiplier.md) needs nine. Here is the whole matrix, including non-twin prime pairs and a separate sharp law when the nonzero-deficit assumption is dropped.

Fix length L=m+6 with m≥100 and write P for the odd primorial through m. Assume that the head and plateau residues alone do not fill any odd prime p≤m (otherwise no shift can pass). The tail forces the shift to be a multiple of P. At each fringe prime p=m+d in (m,L], require all six deficits C_j=T_j−D to be nonzero modulo p. This guarantees in particular that slope zero passes there: if the seven head/plateau values are reduced mod p>100 they cannot fill p.

**Exact worst-case first passing multiplier (over heads).**

| Fringe shape | First passing multiplier, worst case |
|---|---:|
| no prime | 1 |
| single prime at d=1,2,3,4,5,6 | 6,6,4,3,3,2 |
| pair at (1,3), (1,5), (2,4), (2,6), (3,5), (4,6) | 9,8,7,7,6,4 |

These are exact for every given m and allowed fringe shape, not merely a maximum over examples. There are at most two primes in the six-position fringe: three odd primes in six consecutive positions above 3 would have to be three successive odd numbers. Their separation is even.

To prove the table, divide all deficits at the fringe by P, which is a unit. In the cell indexed by multiplier t and hole k (1≤k≤d), head position j fills the hole iff its normalized deficit is t(6−j−k) modulo p. For 1≤t≤10 these integer demands lie in [-50,50], and p>100 makes their reductions injective, including zero. Zero is not available. Each of the six positions can therefore choose a single nonzero integer demand (or an unused value). This is a six-row finite cover, with columns indexed by required (t,k). The replay tests every subset of multipliers that can be vetoed, not just consecutive subsets. Combining two prime menus is then exact by CRT. The j with 6−j−1=0 never hits the first hole, so any one prime vetoes at most five of the first ten; this also proves the starting enumeration is exhaustive. The replay tests only a slice of multipliers, but its table always exhibits a pass within that slice. Every winning choice of demands can be implemented: set each deficit to P times a CRT lift, choosing decreasing absolute deficits via arbitrary multiples of the fringe product, then translate the head and plateau so that the head starts at zero. The forced primes see only zeros and the head can be taken strictly increasing. An unused value means any nonzero residue not among the applicable claims at that head position, or any extra compatible nonzero value if only an inclusion of the veto set is needed for the lower bound.

For a literal second witness for the 9P case, take L=142, m=136, and head P·(0,10552,20143,29734,39321,40000), plateau 48904P. In order the first eight vetoes are 137,137,137,139,137,139,137,139; the ninth multiplier passes.

**Without nonzero deficits, there is no uniform constant multiplier.** Provided the forced primes pass, P times the product Q of all fringe primes always works, since every fringe slope is then zero and the seven values occupy at most seven residues. This bound is sharp for each m: choose head and plateau all multiples of P Q, with the head strictly increasing below the plateau. For every prime p≤L the full length-L tuple is then an arithmetic progression modulo p, so an allowed slope has to vanish at every such odd prime. In particular with m=p−1 and p unbounded prime, the worst-case multiplier is at least p. This is a movable-head nonuniformity; it does not contradict fixed-head results that discard finitely many primes.

The cover is the shift-side analogue of the [optional-site conflict hypergraph](https://github.com/eliottcassidy2000/abstract-structures/blob/1d7b16f2126911b22a17d2807a88c96c2cb9e947/abstract-concepts/gilbreath-optional-prime-conflict-hypergraph.md): one needs a common head value across several holes, just as one needs a common start across several proposed extra primes. Neither exact local model gives a consecutive-prime packet or a Gilbreath proof.

```js
const {table,single,counts}=(()=>{
const S=6,N=10;
function can(d,T,ret=false){
 if(T.length===0)return ret?[]:true;
 let n=d*T.length;
 const opt=Array.from({length:S},(_,j)=>{
  const M=new Map();for(let i=0;i<T.length;i++)for(let k=1;k<=d;k++){let v=T[i]*(S-j-k);if(v)M.set(v,(M.get(v)||0n)|(1n<<BigInt(i*d+k-1)));}return [...M].map(([v,m])=>[j,v,m]);
 });
 const col=Array.from({length:n},(_,q)=>opt.flat().filter(([j,v,m])=>m&(1n<<BigInt(q))));
 const bits=col.map((_,i)=>1n<<BigInt(i));let ans=[];
 function dfs(U,left){
  if(!U)return true;
  let cand=null;
  for(let q=0;q<n;q++){if(!(U&bits[q]))continue;
   const cc=col[q].filter(([j])=>left>>j&1);
   if(!cc.length)return false;if(!cand||cc.length<cand.length)cand=cc;
  }
  for(let [j,v,m]of cand){ans.push([j,v]);if(dfs(U&~m,left^(1<<j)))return true;ans.pop();}
  return false;
 }
 return dfs((1n<<BigInt(n))-1n,63)?ret?ans:true:false;
}
const st=h=>Array.from({length:N},(_,i)=>i+1).filter((_,i)=>h>>i&1),good=[];
good[1]=Array.from({length:1<<N},(_,i)=>i).filter(x=>st(x).length<=5);
for(let d=2;d<=6;d++)good[d]=good[d-1].filter(x=>can(d,st(x)));
const table=[];
for(let d=1;d<=6;d++)for(let e=d+2;e<=6;e+=2){
 let w=0,ex;for(let a of good[d])for(let b of good[e]){let v=a|b,t=0;while(v>>t&1)t++;if(t>w){w=t;ex=[a,b]}}
 table.push([d,e,w,ex.map(st),ex.map((x,i)=>can(i===0?d:e,st(x),true))]);
}
return {table,single:good.slice(1).map(A=>Math.max(...A.map(v=>{let t=0;while(v>>t&1)t++;return t}))),counts:good.slice(1).map(x=>x.length)};
})();
if(single.join()!=="5,5,3,2,2,1"||table.map(x=>x[2]).join()!=="8,7,6,6,5,3"||counts.join()!=="638,260,79,25,19,11")throw Error("fringe table");
const H=[0,10552,20143,29734,39321,40000],D=48904;
const mod=(x,p)=>(x%p+p)%p;
const blocks=Array.from({length:9},(_,i)=>[137,139].filter(p=>new Set(Array.from({length:142},(_,j)=>mod((H[j]??D)+j*(i+1),p))).size===p));
if(blocks.map(x=>x.join()).join(";")!=="137;137;137;139;137;139;137;139;")throw Error("literal witness");
```
