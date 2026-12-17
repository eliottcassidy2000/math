# The sharp frozen-wheel palette is a densest admissible tuple

[Shannon’s palette compression](https://github.com/eliottcassidy2000/math/blob/7d7937d3ccb196eb0376b48067e62b7ac3d5be50/research/gilbreath-real-stride-wheel-compressed-offset-palettes.md) allows the floor residue to vary and first takes a union over all wheel phases. Freezing the actual residue along a longer real-stride approximation removes that union. Because the wheel is fixed for the given offset set, the extra factor of wheel size changes the constant, not the logarithmic exponent.

Let E be a fixed nonempty finite set of integer cumulative offsets. Define A(E) as the largest cardinality of a subset of E missing at least one residue modulo every prime. Suppose M distinct checkpoints in [X,2X] are prime and are given by floor(beta+j alpha)+e_j with e_j in E, 1<=alpha<=X^C. Then
```
M = O_(E,C)((log X)^(2 A(E))).
```
With an exact integer nominal stride, the exponent is A(E), not 2 A(E). A fixed rational denominator works too, at a constant-factor cost. For E an interval of K offsets, A(E) is exactly max{r:H(r)<K}, where H is the minimal diameter in the [narrow admissible tuples problem](https://link.springer.com/article/10.1186/s40687-014-0012-7). Its known H(r) bounds give A(E)=Theta(K/log K), under no prime-tuples conjecture. The exponent statement treats each E as fixed; the implicit constant grows with the wheel and is not uniform in K.

## Freeze the residue, not just the quotient floor

Let W be the product of all primes at most |E| (empty product 1). For each possible frozen phase z modulo W, the surviving palette is
```
E_z = {e in E : gcd(z+e,W)=1}.
```
Every E_z is admissible: it misses −z at primes dividing W, and a prime larger than |E| cannot be covered. Conversely any admissible A contained in E admits at least one common z, by choosing a missing residue at each prime and using CRT. Thus max_z |E_z|=A(E). Adding arbitrarily many further primes cannot reduce this worst phase, since the same argument realizes every admissible subset using any finite enlarged wheel. This is an exact statement about compression by a frozen wheel, not a lower bound on real prime-run length.

Take N=floor(sqrt(M−1)) and apply Dirichlet to alpha/W. There is 1<=b<=N and an integer a divisible by W such that |b alpha−a|<=W/N. For N>W, a is positive. Along j=bk, 0<=k<=N, write the checkpoint as
```
ak + floor(beta+k(b alpha−a)) + e_(bk).
```
The residual floor has at most W+1 values on contiguous intervals of k. Freeze it on a largest interval, of length at least (N+1)/(W+1). Because W divides a and all primes exceed W, every offset on that interval lies in a single E_z. The integer-stride CRT obstruction now bounds that interval by O_(E,C)((log X)^A(E)). Squaring gives the result. For integer stride, sample every W indices with no residual drift, and for fixed rational denominator B sample every WB. This avoids the squaring.

## Exact small palettes

| Interval size K | Exact A(E) | Real-stride exponent | Integer-stride exponent |
| ---: | ---: | ---: | ---: |
| 30 | 8 | 16 | 8 |
| 100 | 23 | 46 | 23 |

The [Engelsma–Sutherland tuple tables](https://math.mit.edu/~primegaps/) give the same answers from diameters 26,30 (eight and nine) and 94,100 (23 and 24). Here is a self-contained small replay, which at first uses only primes through 23. Once it bounds the palette by 23, all higher primes are automatically irrelevant.

```js
function capacity(K){
 const P=[2,3,5,7,11,13,17,19,23];
 const mask=P.map(p=>Array.from({length:p},(_,r)=>{
  let m=0n;for(let h=r;h<K;h+=p)m|=1n<<BigInt(h);return m;
 }));
 const seen=P.map(()=>new Set());
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 let best=0;
 function go(i,S){
  const n=pop(S);if(n<=best)return;
  if(i===P.length){best=n;return;}
  if(seen[i].has(S))return;seen[i].add(S);
  const C=mask[i].map(m=>S&~m).sort((a,b)=>pop(b)-pop(a));
  for(const T of C){go(i+1,T);if(best===n)break;}
 }
 go(0,(1n<<BigInt(K))-1n);return best;
}
if(capacity(30)!==8||capacity(100)!==23)throw Error('wheel capacity');
```

This makes the two problems translate in both directions at the uncertainty-budget level: knowing the densest admissible tuple gives the best possible frozen-wheel palette size, and any sharp palette computation solves the corresponding admissible-subset question. None of that says the worst phase occurs on an actual prime run or forces bounded cumulative displacement at the Gilbreath wall.
