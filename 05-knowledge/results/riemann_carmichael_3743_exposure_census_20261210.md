# Trying to expose the next Carmichael starter support: {3,7,43}

December 10, 2026. The [two-starter construction](carmichael_globally_exposed_37_minima_cauchy_20261210.md) shows that {3,7} can be the only minimizing support on a fixed odd-part rail. The analogous three-starter trial does not behave that way in a certified box. For D=3^a·7^b·43^c with 2≤a≤18, 1≤b≤18, 1≤c≤15, the complete census is:

| Minimum v₂ of a totient with odd part D | Number of exponent triples |
|---:|---:|
| 1 | 282 |
| 2 | 4284 |
| 3 | 24 |

The support {3,7,43} always has grade three in this domain: it consumes 3²·7 before powers are assigned. In every one of the 24 rails where this support minimizes, there are at least 26 minimizing supports. The unique rail attaining 26 is (a,b,c)=(3,10,13). Its totient 104839290652551919744015141309512 has exactly 52 integer preimages, since there are no lower-grade supports and every grade-three support yields two lifts.

## One-row replacement rules out unbounded slabs

For any fixed c, if p=2·3^i·7^j·43^c+1 is prime and i≤a−1, j≤b, then {3,7,p} is a distinct grade-three support. It exhausts the 43-row, and the retained starter primes absorb the residual 3- and 7-rows. Thus the same prime certificate excludes unique exposure for all larger a,b. The replay gives the following sufficient pairs (a,b): if one pair is dominated coordinatewise, unique exposure is impossible simultaneously for every c=1,…,15.

    (4,11), (5,7), (6,5), (7,4), (19,3)

These rectangles are not claimed exhaustive for one-row replacements, let alone for other replacements. Outside them the finite box still has no unique exposure. For unbounded c there is no asserted prime-existence theorem.

## Exact replay (JavaScript)

Enumerate primes of the form 2^w·3^i·7^j·43^k+1 for w≤3. A support's summed odd demands are a lower corner in (a,b,c): a coordinate is free to increase exactly when its prime is selected in the support. Thus each support contributes once to the appropriate product of singleton coordinates and upper rays. No restriction to an artificially chosen roster is needed: any prime dividing an actual preimage at grade at most three appears in these loops.

```js
function pow(a,e,n){
 let x=1n;
 while(e){if(e&1n)x=x*a%n; a=a*a%n; e>>=1n;}
 return x;
}
function composite(n){
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])
  if(n%p===0n)return n!==p;
 let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  a%=n;if(!a)continue;
  let x=pow(a,d,n);if(x===1n||x===n-1n)continue;
  for(let i=1;i<s&&x!==n-1n;i++)x=x*x%n;
  if(x!==n-1n)return true;
 }
 return false; // not certified composite; no primality claim
}
function gcd(a,b){a=a<0n?-a:a;while(b){const r=a%b;a=b;b=r;}return a;}
function cert(n,F){
 if(composite(n))return false;
 for(const p of F)if(![2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n].some(a=>pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/p,n)-1n,n)===1n))
  throw Error("prime not certified "+n);
 return true;
}

const result=(()=>{
const A=18,B=18,C=15;
const cand=[];
const f=Array.from({length:C+1},()=>[]);
for(let w=1;w<=3;w++)for(let a=0;a<=A;a++)for(let b=0;b<=B;b++)for(let c=0;c<=C;c++){
 const p=(1n<<BigInt(w))*3n**BigInt(a)*7n**BigInt(b)*43n**BigInt(c)+1n;
 if(!cert(p,[2n,...(a?[3n]:[]),...(b?[7n]:[]),...(c?[43n]:[])]))continue;
 cand.push([w,a,b,c,p===3n?1:p===7n?2:p===43n?4:0]);
 if(w===1&&c>0)f[c].push([a,b,String(p)]);
}
const M=(A+1)*(B+1)*(C+1), bin=Array.from({length:4},()=>new Uint32Array(M));
const ix=(a,b,c)=>(a*(B+1)+b)*(C+1)+c;
function put(w,a,b,c,s){
 if(a>A||b>B||c>C)return;
 for(let i=a;i<=((s&1)?A:a);i++)for(let j=b;j<=((s&2)?B:b);j++)for(let k=c;k<=((s&4)?C:c);k++)bin[w][ix(i,j,k)]++;
}
for(let i=0;i<cand.length;i++){const [w,a,b,c,s]=cand[i];put(w,a,b,c,s);
 for(let j=i+1;j<cand.length&&w+cand[j][0]<=3;j++){const [u,d,e,f,t]=cand[j]; const ww=w+u,aa=a+d,bb=b+e,cc=c+f,ss=s|t;if(aa>A||bb>B||cc>C)continue;
  put(ww,aa,bb,cc,ss);
  for(let k=j+1;k<cand.length&&ww+cand[k][0]<=3;k++){const [v,g,h,i,o]=cand[k];put(ww+v,aa+g,bb+h,cc+i,ss|o);}
 }
}
let hist=[0,0,0,0],min=1e9,ext=[];
for(let a=2;a<=A;a++)for(let b=1;b<=B;b++)for(let c=1;c<=C;c++){
 const i=ix(a,b,c), w=[1,2,3].find(j=>bin[j][i]);
 hist[w]++;
 if(w===3){let n=bin[3][i];if(n<min){ext=[];min=n;}if(n===min)ext.push([a,b,c]);}
}
const slabs=f.slice(1).map(g=>g.filter(([a,b])=>!g.some(([d,e])=>d<=a&&e<=b&&(d<a||e<b))));
return {candidates:cand.length,hist,min,ext,slabs};
})();
if(result.candidates!==1076 || result.hist.join()!=="0,282,4284,24" ||
 result.min!==26 || JSON.stringify(result.ext)!=="[[3,10,13]]")
 throw Error("grade census");
for(const [a,b] of [[4,11],[5,7],[6,5],[7,4],[19,3]])
 if(!result.slabs.every(row=>row.some(([i,j])=>i<=a-1&&j<=b)))
  throw Error("slab certificate");
```
