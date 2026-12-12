# The first Gilbreath height drop has an exact dyadic law for every gap cap

Let \(K\ge2\) be a cap on prime **half-gaps**; the ordinary cap is \(2K\). Depth zero is the gap word, and depth \(d\) uses \(d+1\) gaps. We characterize the last possible apex of height \(K-1\) in the residue-admissible model, with an unconditional consequence for actual prime blocks above the finite sieve primes.

* If \(K\equiv1\pmod3\), height \(K-1\) is already absent at depth 1.
* If \(K\equiv2\pmod3\), its last possible depth is 1.
* If \(3\mid K\), let \(q\) be the least odd prime not dividing \(K\), \(m=q-2\), and \(B=2^{1+\lfloor\log_2 m\rfloor}\). The last depth \(d_*(K)\) is given by the finite test below, and
  \[
  q-3\le d_*(K)\le B-1 .
  \]
  For every fixed \(q\ge5\), both extremes occur for infinitely many \(K\) with that least missing prime.

Here admissible means that the ordinary marked offsets \(0,2g_0,2(g_0+g_1),\ldots\) miss at least one class modulo every prime. This does not assert occurrences among actual primes. The cutoff \(d_*(K)+1\) holds unconditionally for actual prime starts above \(B+1\) in the third case, and above 3 in the first two.

## The two endpoints of the alphabet

The first row is bounded by \(M=K-1\). A late apex \(M\) forces row 1 to be entirely \(\{0,M\}\), with at least one \(M\). Backwards, when all children are 0 or \(M\), all parents agree modulo \(M\); if one child is \(M\), its endpoint parents force all other parents into the same two-point alphabet. At the raw row the necessary alphabet is therefore \(\{1,K\}\): the only pair in \([1,K]\) at distance \(K-1\) is 1 and \(K\). For \(K=2\) that alphabet is simply the whole raw interval.

Modulo 3, two consecutive half-gaps with the same nonzero residue fill every class among their three marked sites. If \(K\equiv1\), no such \(\{1,K\}\) pair can occur. If \(K\equiv2\), the gaps must alternate, so row 1 is constant \(M\) and row 2 is zero. The two-gap word \(1,K\) is admissible and gives \(M\) at depth 1.

If \(3\mid K\), all \(K\)-steps are stationary modulo 3 and a 1-step advances one class. There can be at most one 1, since a second would visit the third class. Thus the entire word has form \(K^a\,1\,K^b\). Row 1 is \(M\) times a binary word with its only marked positions \(a-1,a\), omitting an endpoint position when it is outside the word. After another \(a+b-1\) differences, the two taps give
\[
 {a+b-1\choose a-1}+{a+b-1\choose a}={a+b\choose a}\pmod2.
\]
Hence the literal apex at depth \(a+b\) equals \(M\) **if and only if \(a\) and \(b\) have disjoint binary supports**. For \(a+b>0\) the only other output in this chart is zero.

## Exact finite sieve and sharp bounds

For an odd prime \(p\mid K\), only two site residues occur, so \(p\) gives no obstruction. For \(p\nmid K\), dividing the half-offsets by \(K\) and translating by \(-a\) gives two circular intervals
\[
 [-a,0]\ \cup\ [K^{-1},K^{-1}+b]\pmod p.
\]
This union must miss a class. The first missing prime \(q\) forces \(a,b\le q-2\); a longer flank on its own would fill the modulus. Therefore \(d_*(K)\) is the largest positive sum \(a+b\) of two integers from \([0,q-2]\) with disjoint binary support and with these interval unions proper at every \(p\nmid K\), \(q\le p\le a+b+2\). Larger primes have too many classes to be covered. The modulus 2 is harmless for ordinary even offsets. This test is also sufficient in the residue model, by the explicit gap word.

The lower bound comes from \((a,b)=(q-3,0)\); no prime \(p\ge q\) can be filled by its \(q-1\) marked sites. The upper bound is the largest bitwise union of two numbers at most \(m\). It is realized as a bit pattern by \((a,b)=(B/2,B/2-1)\). To make that pair admissible, require \(K\equiv0\) at every odd prime below \(q\), and require \(K^{-1}\equiv-a\) at each prime from \(q\) through \(B+1\). The right interval now starts at the left interval's start and fits inside it. These independent congruences give an infinite progression of caps by CRT. To realize the lower extreme, use \(K\equiv1\pmod q\) and the same divisibility below \(q\). Then the intervals concatenate modulo \(q\) and cover it whenever \(a+b\ge q-2\).

Here is the special role of the Fermat primes. If \(K\not\equiv1\pmod q\), the pair \((q-2,0)\) is admissible: at \(q\) the long flank misses just class 1 and the singleton does not fill it. If \(q-1\) has at least two set bits, partition those bits into two nonempty parts \(a,b\). Then \(a+b=q-1\), both are at most \(q-2\), and the left interval misses precisely \([1,b]\). The right interval of length \(b+1\) can cover all of \([1,b]\) only when it starts at 0 or 1. Neither is allowed here, so depth \(q-1\) is already attainable. No larger odd prime fits into the \(q+1\) sites. Consequently **\(q-2\) can be the last depth only if \(q-1\) is a power of two**, which makes prime \(q\) a Fermat prime. For such a \(q\), the exact answer is \(q-3\) when \(K\equiv1\pmod q\), and \(q-2\) otherwise.

For example, \(K=9\) (ordinary gaps at most 18) has \(q=5\) and \(d_*=3\): height 8 disappears by depth 4, while the residue-admissible word \(1,9,9,9\) has literal apex 8 at depth 3. The residue formula is only for the first height \(K-1\), not the deeper descent to binary.

## Replay

The following checks several complete small CRT distributions and independently compares the endpoint-word criterion against literal differences on 431 admissible tests.

```js
function primes(n){const q=[];for(let p=2;p<=n;p++)if(q.every(r=>p%r))q.push(p);return q;}
function apex(a){a=a.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
function admissible(a){
 const x=[0];for(const h of a)x.push(x.at(-1)+2*h);
 return primes(x.length).every(p=>new Set(x.map(z=>z%p)).size<p);
}
function capData(q,residue){
 const m=q-2,k=Math.floor(Math.log2(m)),hi=2**(k+1)-1;
 let best=-1,ex=null;
 for(let a=0;a<=m;a++)for(let b=0;b<=m;b++){
  if((a&b)||!(a+b)||a+b<=best)continue;
  let yes=true;
  for(const p of primes(a+b+2))if(p>=q){
   const K=residue(p);if(!K)continue;
   let t=1;while(t*K%p!==1)t++;
   const S=new Set();for(let i=-a;i<=0;i++)S.add((i%p+p)%p);
   for(let i=0;i<=b;i++)S.add((t+i)%p);
   if(S.size===p){yes=false;break;}
  }
  if(yes){best=a+b;ex=[a,b];}
 }
 return [best,ex,hi];
}
function histogram(q){
 const hi=2**(Math.floor(Math.log2(q-2))+1)-1,ps=primes(hi+2).filter(p=>p>=q),R={},bank=new Map();
 function walk(j){
  if(j===ps.length){
   const d=capData(q,p=>bank.get(p))[0];R[d]=(R[d]??0)+1;return;
  }
  const p=ps[j];
  for(let y=+(j===0);y<p;y++){bank.set(p,y);walk(j+1);}
 }
 walk(0);return R;
}
function check(){
 let n=0;
 for(let K=2;K<=54;K++)for(let d=1;d<=8;d++)for(let b=0;b<2**(d+1);b++){
  const w=Array.from({length:d+1},(_,i)=>(b>>i)&1?1:K);
  if(!admissible(w))continue;
  const a=w.indexOf(1),r=w.length-1-a;
  const hit=K%3===1?false:K%3===2?d===1&&w[0]!==w[1]:a>=0&&w.lastIndexOf(1)===a&&!(a&r);
  if((apex(w)===K-1)!==hit)throw Error("apex");
  n++;
 }
 return n;
}

const expected={
 5:{"2":1,"3":3}, 7:{"4":1,"6":1,"7":4},
 11:{"8":221,"10":357,"11":204,"12":306,"13":272,"14":274,"15":576},
 13:{"10":17,"12":17,"13":17,"14":25,"15":128},17:{"14":1,"15":15}
};
for(const q of [5,7,11,13,17]){
 const h=histogram(q);
 if(JSON.stringify(h)!==JSON.stringify(expected[q]))throw Error("CRT table");
}
if(check()!==431)throw Error("raw word census");
const rex=[];
for(const K of [3,6,9,15,30,60,105,210,525]){
 const q=primes(K+5).find(p=>p>2&&K%p!==0);
 const [d,[a,b]]=capData(q,p=>K%p);
 const w=Array(a).fill(K).concat(1,Array(b).fill(K));
 if(!admissible(w)||apex(w)!==K-1||w.length-1!==d)throw Error("witness");
 rex.push([K,q,d,a,b]);
}
console.log({expected,checks:check(),rex});
```
