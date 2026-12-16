# Full-mask wheel minimum across all width-eight prefix ratios

The [eighth-power tiling at ratio zero](https://github.com/eliottcassidy2000/math/blob/321b7e08228542ddc50d983250a85069d761e5c9/research/gilbreath-width-eight-eighth-power-wheel-exact-obstruction-arity.md) and [the ratio-minus-one construction](https://github.com/eliottcassidy2000/math/blob/e837cdfdeea80a8af454254d50541d43901f308c/research/gilbreath-width-eight-optimal-wheel-covers-via-coset-tiling.md) settle fixed prefixes. Can any other ratio save the last arm? At four primes the answer is no: a modular moment rules out **every** possible prefix ratio at the cardinality lower bound. The model is the common width-eight (1,5) prefix with full third alternatives and two prescribed first hits. These are synthetic offset tapes, not consecutive primes.

## Full-mask minimum: one above the counting bound

For a prime p=8m+1 where the eighth-power cosets of 1,…,8 are distinct, every multiplicative coset of the order-m subgroup H yields a disjoint tiling of the nonzero residues by the m sets d·{1,…,8}. Set C/K=6 mod p. The last eight gaps in the prefix are then 11 in normalized coordinates; looking backwards from the seam shows that the prefix already contains the entire tile −11·{1,…,8}. Omit this tile from the tiling given by d∈−11H. The remaining at most m−1 tiles cover every prefix hole. Choose positive even C,K with C≡6K mod p, K≡1 mod p, C≡K≡1 mod 3, and 0<C<3K (choose C first, then K sufficiently large). For each tile's mark d, solve C+Kt≡d mod p and t≡2 mod 3. Lift t until C+Kt>2(C+5K). These inequalities give the two strict first hits as in the ratio-zero note. Scaling by the product of other primes up through the number of addresses, except 3, collapses them without moving the obstruction. At 3 both full blocks have zero steps and the alternating prefix visits just two residues. Larger primes have more residues than addresses. This construction makes no claim that m−1 is always necessary.

A cover of size m−2, if possible, uses all 17 distinct prefix residues and all 8 residues of each new tile without repetition, since 17+8(m−2)=p. Normalize K=1 (if K=0 the alternatives have identical traces, so no cover this small is possible at these large primes). The 16 nonzero seam-relative prefix residues must then contribute exactly two per eighth-power coset, since every tile contributes one. There is a further necessary modular power-sum test: for every 0<e<p−1 such that Σ(j=1…8) j^e=0 mod p, the prefix power sum must be zero. Indeed every tile contributes d^e times zero, and the sum over the whole field vanishes. This uses cancellation in the prime field, not merely equal coset counts.

Exact residue scan:

| p | Counting bound | Prefix ratios passing coset balance | Extra exponent e | Ratios surviving e | Exact minimum |
|---|---:|---:|---:|---:|---:|
| 3617 | 450 | 9 | 2595 | 0 | 451 |
| 5417 | 675 | 18 | 369 | 0 | 676 |
| 7433 | 927 | 21 | 3569 | 0 | 928 |
| 17657 | 2205 | 46 | 17053 | 0 | 2206 |

K=0 case: if normalized scaling is unavailable, the prefix and all full third alternatives have common constant gap C mod p. Their combined trace then has at most 25 elements, too few. The conditional coset tiling and power-sum tests concern only full alternatives; the much larger alternating private-hole constructions do not contradict a minimum covering count.

## Replay

```js
function pow(x,n,p){let a=1;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
function prefix(p,c){
 let x=0,S=[0];
 for(let j=0;j<16;j++)S.push(x=(x+c+(j<8?1-j%2:5))%p);
 return new Set(S.map(y=>(y-x+p)%p));
}
for(const [p,e,n] of [[3617,2595,9],[5417,369,18],[7433,3569,21],[17657,17053,46]]){
 const m=(p-1)/8, js=Array.from({length:8},(_,i)=>i+1);
 const roots=js.map(j=>pow(j,m,p));
 if(!prime(p)||new Set(roots).size!==8||js.reduce((s,j)=>s+pow(j,e,p),0)%p!==0)throw Error("premises");
 let pass=0;
 for(let c=0;c<p;c++){
  const S=prefix(p,c);if(S.size!==17)continue;
  const v=Array(8).fill(0);
  for(const x of S)if(x)v[roots.indexOf(pow(x,m,p))]++;
  if(!v.every(t=>t===2))continue;
  pass++;
  if([...S].reduce((s,x)=>s+pow(x,e,p),0)%p===0)throw Error("surviving prefix");
 }
 if(pass!==n)throw Error("census");
 const H=prefix(p,6),T=new Set(H); let used=0;
 for(let h=1;h<p;h++)if(pow(h,m,p)===1&&h!==1){
  used++;
  for(const j of js)T.add(((p-11)*h%p)*j%p);
 }
 if(T.size!==p||used!==m-1)throw Error("tiling");
}
```
