# Primorial-or-double census through ten million

Apply the [exact fringe law](https://github.com/eliottcassidy2000/math/blob/457f3ed5c38614ac319d8d5c4cd9f5c664c04c25/research/gilbreath-local-primorial-law-all-prefix-lengths.md). At p>109 let a be the product of all smaller odd primes reduced mod p. The only exceptional lengths are p+4 and p+5 if 4a≡−35; or p+5 if a≡−7,−11,−13,−18. To find the exceptions exactly one need not recompute that primorial for every p.

Use a binary product tree of the odd primes. In each node store the product of the primes in that interval. The inherited prefix is the product of all preceding primes, reduced modulo the node's product. The left child receives the same prefix reduced; the right child first multiplies by the entire left product and then reduces. At leaves this gives the precise marked prefix mod p, and all products and remainders below use exact integers.

There are **664,578 odd primes** through 10,000,000. The full p>109 output is:
```
prime       prefix residue     bad endpoint counts
137         124                142
317         229                321, 322
349         336                354
16567       16554              16572
229589      229571             229594
1318451     1318433            1318456
```
The last two exceptional counts beyond the earlier 100,000 scan are **229,594 and 1,318,456**, both involving the same −18 residue. This is a finite exact local census, not an asymptotic frequency prediction or a prime-packet result.

Three distinct archive mechanisms: the [complete-phase primorial calculation](https://github.com/eliottcassidy2000/math/blob/c954d10268548f7698fe8c179712b7176e580cb2/research/gilbreath-complete-phase-primorial-exceptions-through-ten-million.md) supplies the batch-remainder design but uses a different boundary test; the [guarded 998001 atlas](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates retaining each named carry rather than only a count; the [7/349 Eisenstein comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/1ed21009360ff09adbe4bf5434a2d2f90ec8f4ab/concepts/shared-height/seven-349-common-donor-eisenstein-height.md) is a separate occurrence of 349 with its own marked local read, not a claimed arithmetic identity with this census.

```js
function scan(X){
const F=new Uint8Array(X+1);for(let p=3;p*p<=X;p+=2)if(!F[p])for(let q=p*p;q<=X;q+=2*p)F[q]=1;
const P=[];for(let p=3;p<=X;p+=2)if(!F[p])P.push(p);
const leaves=P.map(BigInt),T=[leaves];while(T.at(-1).length>1){const a=T.at(-1),z=[];for(let j=0;j<a.length;j+=2)z.push(a[j]*(a[j+1]??1n));T.push(z);}
const O=[];
function rec(k,i,prefix){
 if(!k){const p=P[i];if(p<=109)return;const a=Number(prefix);
 if((4*a+35)%p===0||[7,11,13,18].some(s=>(a+s)%p===0)){const type=(4*a+35)%p===0?"pair":"single";O.push([p,a,type,type==="pair"?[p+4,p+5]:[p+5]]);}return;}
 const a=T[k-1][2*i],b=T[k-1][2*i+1];rec(k-1,2*i,prefix%a);if(b)rec(k-1,2*i+1,(prefix%b)*(a%b)%b);
}
rec(T.length-1,0,1n);return {X,num:P.length,res:O};
}
const x=scan(10000000);
if(x.num!==664578||x.res.map(([p,a])=>[p,a].join(':')).join(',')!=='137:124,317:229,349:336,16567:16554,229589:229571,1318451:1318433')throw Error('census');
```
