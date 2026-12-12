# A sharp local cap-four rule for Gilbreath

A five-gap window of consecutive primes above 5, with every ordinary gap at most 8, contributes a binary cell at the fourth difference of the half-gap row. Its value is the XOR of the first and last half-gap parities. Both the depth and the cap are sharp on actual consecutive primes. The proof only uses avoidance of zero modulo 3 and 5, so the criterion also works for the corresponding wheel words, without requiring guards or a known translation.

Let \(g_i=(p_{i+1}-p_i)/2\), and let \(Dg_i=|g_{i+1}-g_i|\). We use Nemenyi's [cap-three wheel code](https://github.com/eliottcassidy2000/math/commit/187cf94aabaa60c287ed26f45c0a320ec4fcad37) as the starting point, but do not assume any bracket. Compare Littlewood's [general signed chambers](https://github.com/eliottcassidy2000/math/commit/2dcc2713227f7dc11fb867a3b8bfe59edc24aece): in this local range the result holds uniformly over all signs, including equality walls.

## Proof on five gaps

1. The only way adjacent half-gaps in \([1,4]\) differ by 3 is \(1,4\) or \(4,1\). Both steps have the same nonzero increment modulo 3 in ordinary units, so the three consecutive sites would cover all residues modulo 3. Hence the first difference row is bounded by 2.
2. If the fourth difference is 2, the four contributing first-row entries must all be 0 or 2: this is the depth-three maximum-cone test. Furthermore, the XOR of their high bits must be 1, since the third Pascal row has all four entries odd. The test follows by induction: to produce 2 the preceding two cells must be 0 and 2; the cone of the parent equal to 2 forces evenness on all but one initial cell, and parity of the zero parent forces that last cell to be even too.
3. Four even first differences mean the five half-gaps have a common parity. If even, they lie in \(\{2,4\}\) and must alternate: repeating either step gives all three residues modulo 3. Thus all four first differences are 2 and their high-bit XOR is 0. If odd, the gaps are in \(\{1,3\}\), and the high bits in the first row are successive XORs of the indicators of a 1. Their XOR telescopes to a test of whether the two endpoints differ. There can be at most one 1, because 3 has zero increment modulo 3 and two occurrences of 1 would force a zero site. Different endpoints would therefore give four consecutive 3s, covering all five residues modulo 5. Again the high-bit XOR is 0.
4. So the fourth difference is at most 1. In parity the fourth-step matrix is \((I+S)^4=I+S^4\) over \(\mathbf F_2\), with \(S\) the one-place shift. This gives the claimed bit.

## Sparse localization and matrix rank

In any finite half-gap row coming from an odd-prime interval above 5, let \(J\) be the indices with half-gap at least 5. The difference between the actual fourth row and the binary endpoint-XOR row is an even, nonnegative vector supported on \(\bigcup_{j\in J}[j-4,j]\) (intersect with valid output starts). In particular at most \(5|J|\) cells can be nonbinary, regardless of how large those exceptional gaps are. At any subsequent depth a nonbinary cell must see one of the exceptional fourth-row cells in its cone, since differences preserve the binary alphabet.

For a prescribed set \(I\) of good starts, the corresponding rows of \(I+S^4\) are the mod-two incidence vectors of edges \(i\to i+4\). These edges are a subgraph of four disjoint paths, so their rank on the ambient free parity variables is exactly \(|I|\): every nonempty linear combination has a least vertex of degree one. This is a marked orientation-mask statement, not a rank assertion on parities that can actually arise from primes, nor a claim about forgetting orientation labels in the tournament quotient.

Sharpness: consecutive primes \(47,53,59,61,67\) give half-gaps \((3,3,1,3)\) with third difference 2. Consecutive primes \(137,139,149,151,157,163\) give half-gaps \((1,5,1,3,3)\) with fourth difference 2. Thus replacing 8 by 10 is false, even for local windows of actual primes. The result localizes potential defects but does not prove that the prime-prefix left edge avoids them at unbounded depth; Gilbreath remains open.

## Exact replay

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function value(a){while(a.length>1)a=D(a);return a[0]}
function wheel(a,p){
  let s=0,mask=1;for(const g of a){s+=2*g;mask|=1<<(s%p)}
  return mask!==(1<<p)-1;
}
let admissible=0;
for(let n=0;n<4**5;n++){
  const a=Array.from({length:5},(_,i)=>1+((n>>(2*i))&3));
  if(!wheel(a,3)||!wheel(a,5))continue;admissible++;
  if(value(a)!==((a[0]^a[4])&1))throw Error('wheel');
}
const sieve=new Uint8Array(250001),p=[];
for(let n=2;n<sieve.length;n++)if(!sieve[n]){
  if(n>5)p.push(n);for(let m=n*n;m<sieve.length;m+=n)sieve[m]=1;
}
const gaps=s=>s.slice(1).map((x,i)=>(x-s[i])/2);
let primeWindows=0;
for(let i=0;i+5<p.length;i++){
  const a=gaps(p.slice(i,i+6));
  if(Math.max(...a)>4)continue;primeWindows++;
  if(value(a)!==((a[0]^a[4])&1))throw Error('prime');
}
for(const s of [[47,53,59,61,67],[137,139,149,151,157,163]]){
  if(String(p.slice(p.indexOf(s[0]),p.indexOf(s[0])+s.length))!==String(s)
     || value(gaps(s))!==2)throw Error('sharpness');
}
console.log({admissible,primeWindows});
```
