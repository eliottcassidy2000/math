# Two marked endpoints of an alternating tape have an exact apex

The [one-ended certificate](https://github.com/eliottcassidy2000/math/blob/afc0ce0ec7d4ab32d8e51aef023eb987ea542252/research/euler-gilbreath-one-ended-alternating-unit-transport.md) extends to two arbitrary marked endpoints. This makes it possible to cancel two large edge deviations rather than budget each separately.

Take an even length n≥4, with tape (x,a,b,a,b,…,a,b,y). Set c=|a−b| and define g_c(u)=|u−c| for u≥0. The apex is exactly

    |g_c(|x−a|) − g_c(|y−b|)|.

After one difference the interior is constant c; after two differences it is all zero except for the two endpoint values g_c(|x−a|) and g_c(|y−b|). Further rows just shift those two nonnegative entries closer until they meet at the apex. This works for arbitrary real heights. In particular the unit test does not require either endpoint to be close to its unmodified height. For a fixed left mark, admissible right marks for a unit apex are obtained by solving the two absolute values in g_c(|y−b|)=g_c(|x−a|)±1; there are at most eight candidates before removing negatives and duplicates.

One verified consecutive-prime example is 2,448,671–2,448,757 with half-gaps (4,5,7,5,7,5,7,3): c=2 and the two survivor heights are 1 and 2. Neither side matches its unmodified value and the tape is not a one-discrepancy mirror. Through 20 million, at n=6 there are 3,894 genuinely two-ended alternating tapes (a≠b, x≠b, y≠a), of which 674 are unit; at n=8 there are 34, of which eight are unit. There were none of the templates at lengths 10, 12, 14 in that scan. The interior alternating core for length 2m uses two progression tracks of at least m−1 candidate primes, so on primes above m−1 its period a+b is divisible by every odd prime up through m−1. This is only a necessary condition.

```js
let M=20000000,F=new Uint8Array(M+1),P=[];
for(let p=3;p<=M;p+=2)if(!F[p]){P.push(p);for(let z=p*p;z<=M;z+=2*p)F[z]=1;}
const G=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2);
let rows=[];
for(let n of [6,8,10,12,14]){
 let all=0,unit=0;
 for(let i=0;i+n<=G.length;i++){
  let [x,a,b]=G.subarray(i,i+3),y=G[i+n-1];
  if(a===b||x===b||y===a)continue;
  let j=3;while(j<n-1&&G[i+j]===(j%2?a:b))j++;
  if(j<n-1)continue;all++;
  let c=Math.abs(a-b),v=Math.abs(Math.abs(Math.abs(x-a)-c)-Math.abs(Math.abs(y-b)-c));
  let arr=Array.from(G.subarray(i,i+n));while(arr.length>1)arr=arr.slice(1).map((u,k)=>Math.abs(u-arr[k]));
  if(arr[0]!==v)throw Error([i,n]);unit+=+(v===1);
 }
 rows.push([n,all,unit]);
}
if(String(rows)!=="6,3894,674,8,34,8,10,0,0,12,0,0,14,0,0")throw Error(rows);
```

The two endpoint heights are a sufficient register for this cone, with the actual comparison postponed to their first meeting. It is a local prime certificate, not an anchored renewal theorem.