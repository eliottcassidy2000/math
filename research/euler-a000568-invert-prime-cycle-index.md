# Recover the full prime-root cycle index without listing tournaments

The [Gallai tree equation](https://github.com/eliottcassidy2000/math/blob/0d04e97131367c5308a86adc280be54152e60373/research/euler-a000568-gallai-prime-quotient-recursion.md) requires the aggregate prime-root cycle indices. These can in fact be recovered, with no prime-root census, by doing the subtraction before specializing the cycle variables. The [odd-partition fixed-orientation formula](https://github.com/eliottcassidy2000/math/blob/758afe1be93851f8731900b2a759d3ca99424e99/research/gauss-a000568-cyclotomic-dynkin-gluing.md) supplies the input.

Let T be the cycle index of nonempty tournaments and S that of strongly connected ones including the singleton. Let R be the aggregate of the prime tournament cycle indices, starting at size 3. With ordinary products and plethystic substitution in cycle-index variables,

    S = T/(1+T),     S = p₁ + R∘T.

These are the multivariate species identities for the ordered sequence of strong components and for Gallai substitution. At the cycle-index level, an outer cycle of length j calls the j-th Adams copy of T, which replaces each variable p_i by p_(ij). Because T starts with p₁, substitution by T fixes each monomial at its lowest weight (weight p_i=i). Thus to recover R through weight n, initialize the residual S−p₁. Read its lowest weight layer as the next piece R_n, and subtract R_n∘T from the residual. No higher-weight prime can affect this read. This determines every aggregate prime cycle index uniquely.

The input coefficients are 2^E(λ)/z_λ on each odd partition λ, and zero for any even cycle. Here E(λ) counts unordered pair orbits, and z_λ=∏_j j^(m_j)m_j!. Evaluating the recovered prime polynomial at p_i=x^i counts prime quotient isomorphism classes; evaluating at p_1=x and the other variables zero instead gives the identity-cycle weight, not the number of rigid quotients.

| n | All classes | Strong classes | Prime quotients |
|---:|---:|---:|---:|
| 7 | 456 | 353 | 197 |
| 8 | 6,880 | 6,008 | 4,008 |
| 9 | 191,536 | 178,133 | 136,655 |
| 10 | 9,733,056 | 9,355,949 | 7,906,161 |
| 11 | 903,753,248 | 884,464,590 | 796,876,429 |

At 11 the prime coefficient at the identity cycle type is 131483273057/165, while the total contribution from nonidentity types is 1337728/165. The latter is not the number of symmetric primes, since a prime contributes a fraction of its own weight to each type. The scalar recursion alone cannot perform this inversion: specializing early merges distinct terms p₁^j and p_j, which make different demands on any attached tournament.

Exact replay:
```js
const L=11;
function gcd(a,b){return b?gcd(b,a%b):a}
const f=n=>{let r=1n;while(n>1)r*=BigInt(n--);return r};
function* part(n,m=1){if(!n){yield [];return}for(let a=m;a<=n;a+=2)for(let p of part(n-a,a))yield [a,...p]}
const q=(a,b=1n)=>{let g=gcd(a<0n?-a:a,b);return [a/g,b/g]};
const zero=q(0n),one=q(1n),add=([a,b],[c,d])=>q(a*d+b*c,b*d),neg=([a,b])=>[-a,b],mul=([a,b],[c,d])=>q(a*c,b*d);
const wt=k=>k?k.split(',').map(Number).reduce((a,b)=>a+b,0):0;
const times=(A,B)=>{let C=new Map;for(let [p,u] of A)for(let [s,v] of B){if(wt(p)+wt(s)>L)continue;let k=[p,s].filter(Boolean).join(',').split(',').filter(Boolean).map(Number).sort((a,b)=>a-b).join(',');C.set(k,add(C.get(k)??zero,mul(u,v)));}return C;};
const accum=(A,B,sign=1)=>{for(let [k,v] of B)A.set(k,add(A.get(k)??zero,sign===1?v:neg(v)));};
const T=new Map;
for(let n=1;n<=L;n++)for(let p of part(n)){let e=0,z=1n,m={};for(let i=0;i<p.length;i++){e+=(p[i]-1)/2;for(let j=0;j<i;j++)e+=gcd(p[i],p[j]);m[p[i]]=(m[p[i]]??0)+1;}for(let [a,k] of Object.entries(m))z*=BigInt(a)**BigInt(k)*f(k);T.set(p.join(','),q(1n<<BigInt(e),z));}
const S=new Map;let pow=T;
for(let i=1;i<=L;i++){accum(S,pow,i%2?1:-1);if(i<L)pow=times(pow,T);}
const R=new Map(S);R.set("1",add(R.get("1"),neg(one)));
const Td=new Map;for(let d=1;d<=L;d+=2)Td.set(d,new Map([...T].filter(([k])=>wt(k)*d<=L).map(([k,v])=>[k.split(',').map(x=>Number(x)*d).join(','),v])));
const out=[];
for(let n=3;n<=L;n++){let sum=zero,rigid=zero,nonscalar=zero;for(const p of part(n)){const k=p.join(','),r=R.get(k)??zero;sum=add(sum,r);if(p.every(x=>x===1))rigid=r;else nonscalar=add(nonscalar,r);if(!r[0])continue;
let prod=new Map([["",r]]);for(const d of p)prod=times(prod,Td.get(d));accum(R,prod,-1);
}out.push({n,prime:sum.map(String),identity:rigid.map(String),nonidentity:nonscalar.map(String)});}

console.log(out);
```

This solves the aggregate-weight part of the recursive catalogue. It does not produce a list of representatives of the prime quotients, nor recover each individual automorphism group from the sum. The local-to-global comparison here is between cycle-index substitution and a scalar coefficient projection; the level-11 example likewise shows that a scalar trace can lose the local action, not that the two recursions are the same.
