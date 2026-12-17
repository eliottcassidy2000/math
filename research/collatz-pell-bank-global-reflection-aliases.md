# Whole-bank Pell square aliases are exact binary components

The [width-84 Pell-square bank](https://github.com/eliottcassidy2000/math/blob/694c93693e62b9fc2b2fb010b818144d0fe58d89/research/collatz-pell-square-reflection-quotient-linked-fibres.md) has local addresses e and b−e at each reflecting prime. Even the **whole** prime bank through 30,000 does not determine the joint exponent modulo its period. At 13,121 the two labels 1604 and 5978 extend to identical reports at every other prime, regardless of the other residues, provided the shared 3-adic address is 1604 mod 2187. In contrast the last 2-adic digit at 8191 cannot be hidden by a single-row reflection.

## A linked bank costs one bit per surviving component

Let each exact square report have address set A_i of size one or two modulo its period d_i. Reject if a set is empty. For each prime power dividing the joint period, choose a row of maximal precision at that prime and compare every other row to it at their shared prime-power precision. It is unnecessary to compare all pairs: equality with the maximal-precision representative makes each coordinate compatible, and those prime-power coordinates give an exponent by CRT.

Index the two addresses in each two-point set by a bit, and treat a singleton as a pinned bit. In any row comparison an address projection is either constant or injective on that row's two labels. If both are constant, comparison is either automatic or inconsistent. If just one is constant, comparison either pins the other bit or is inconsistent. If both are injective, intersection size zero, one, or two gives respectively impossibility, two pins, or an equality / inequality of the two bits. Thus consistency is exactly a signed graph with pins. If consistent and c connected components are unpinned, there are exactly 2^c exponent classes modulo the common period, not 2 to the number of locally reflected rows. Distinct solutions differ in a row's actual address, so lead to distinct CRT classes. One address mark per free component is necessary and sufficient. An additional linked lane is just one more singleton row for this purpose. The statement is about exact square outputs: an arbitrary predicate can accept several different outputs at one prime and is not covered by the two-point rule.

## Explicit whole-bank ambiguity

Fix a row of period d and reflection b, and let L0 be the least common multiple of all other periods. Put g=gcd(d,L0). A reflection confined to this single row is possible precisely when 2e≡b mod g and 2e≠b mod d. The first condition is necessary and sufficient for CRT with all other rows unchanged; the second makes the new exponent different. When d/g>2, the existence test is simply gcd(2,g) dividing b: each compatible residue modulo g has more than two lifts, but the reflection equation has at most two fixed labels modulo d.

* At 13,121, (d,b,g)=(6561,1021,2187), giving e≡1604 mod 2187. Its three local lifts are 1604,3791,5978. The middle is fixed and the outer two exchange. They give the same entire square bank when the other rows are left unchanged. Exactly one of the 2187 congruence classes of the other-row exponent carries this single-row ambiguity.
* At 8191, (d,b,g)=(4096,3077,2048). The center is odd, so the other rows already preclude a reflection at that row: 2e cannot equal 3077 mod 2048.

These are distinctions between a local value quotient, one shared exponent, and knowing its actual label, as in the [residue-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md). This neither changes the exclusion horizon nor produces a third join.

## Replay

The census locates uniquely held maximal prime-power coordinates in the full bank. The counts 302 and 256 are counts of coordinates with a reflecting holder and of compatible centers, respectively, not a product count of joint aliases.

```js

const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
const bank=[[5,2,null]];
for(let p=7;p<=N;p++)if(P[p]){
 let x=7%p,y=2,d=0,b=null;do{
 if(x===7%p&&y===p-2)b=d;
 const u=(49*x+120*y)%p;y=(20*x+49*y)%p;x=u;d++;
 }while(x!==7%p||y!==2);
 bank.push([p,d,b]);
}
const factors=d=>{let a=[];for(let q=2;q*q<=d;q++)if(d%q===0){let pow=1;while(d%q===0){d/=q;pow*=q}a.push([q,pow])}if(d>1)a.push([d,d]);return a;};
const maxima=rows=>{let m={};for(let [p,d,b] of rows)for(let [q,a] of factors(d))m[q]=Math.max(m[q]||1,a);return m};
const all=maxima(bank), plain=maxima(bank.filter(x=>x[2]===null));

const lone=[];
for(const [q,a] of Object.entries(all)){
 const r=bank.filter(z=>z[1]%a===0);
 if(r.length!==1||r[0][2]===null)continue;
 const z=r[0],other=maxima(bank.filter(k=>k!==z));
 const g=factors(z[1]).reduce((acc,[p,b])=>acc*Math.min(b,other[p]||1),1);
 lone.push([+q,a,...z,g,g%2===1||z[2]%2===0]);
}
if(lone.length!==302||lone.filter(e=>e.at(-1)).length!==256)throw Error("count");
for(const row of [[2,4096,8191,4096,3077,2048,false],
                  [3,6561,13121,6561,1021,2187,true]])
 if(!lone.some(r=>JSON.stringify(r)===JSON.stringify(row)))throw Error(row);
console.log(lone.length,lone.filter(x=>x.at(-1)).length);

```
