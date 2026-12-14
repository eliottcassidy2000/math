# Real prime windows with the same parity gate need two different residual reads

**Exact finite census on primes through 2,000,000.** Start with half-gaps from prime 3 and iterate adjacent absolute differences. Take eight consecutive cells at depths d=2^j−1. [Hadamard's two-rail identity](https://github.com/eliottcassidy2000/math/commit/6ecf8a0a2cd11e698bfbc834a66c66a2b3578321) says their parities compare the same two length-eight prime-ending strips separated by 2^j prime indices. [Gauss's decoder](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f) gives the minimum edit to make the strips agree. It does not infer the cap or the divided XOR from the shared residue word.

## An actual three-way collision

At depth **7**, the two strips cover the entire 16-prime mod-4 tape. All three windows below have exactly the same tape, the word 10010010 repeated twice, with bits r=(p−1)/2 mod 2. Yet the integer windows are:
```
start    row-7 eight cells         apex after seven further steps
149159   0 0 0 0 0 0 0 0           0
 16231   0 2 0 0 0 0 0 0           2
609527   2 2 2 2 6 2 4 0           0  (not certified cap two)
```
The first and second rows therefore differ in a bit invisible even to the **complete** mod-4 prime tape of that cone, not just to its run length or total count. The third shows that cooling is a logically separate check.

At depth 15 the *two named strips* again both read 10010010 (the intervening strip is not claimed identical). Actual starts 1583, 1142891, 1181311 give apex heights **0,2,6** respectively. At depth 31, strips 10100110 yield **0,2,4** at starts 489887, 622159, 975619. At depth 63 the capped starts 773 and 1335617 have matched strips 01001011 and opposite divided-Pascal outputs, 0 and 2.

## Why there are two mark types

The future cap-two read needs the all-even gate and the scaled Pascal XOR, with no probabilities underneath. In width eight every one of the eight entries contributes to that XOR. An independent magnitude cap is needed before the rule can be used. The matched real-prime windows witness both separations and give test cases for any proposed minimum-read or gluing method. They occur away from the apex anchored at 3, so none contradicts or proves Gilbreath.

## Full audit for the chosen widths

```
depth   windows  all-even   all-even not cap2   all-even cap2 apex2
    0    148924        73                  73                    0
    1    148923       749                 745                    0
    3    148921       607                 570                   20
    7    148917       640                 448                   62
   15    148909       611                 170                   64
   31    148893       611                  42                    5
   63    148861       673                   5                    2
  127    148797       733                   0                    0
  255    148669       720                   0                    0
  511    148413       609                   0                    0
```

The two height-two witnesses at depth 63 occur at 1335617 and 1335637. All checked depth-127, 255 and 511 rows are cap two (indeed the target audit is finite, not an estimate on arbitrary primes). This avoids any model of independence, any hypothetical edits to actual primes, and any inference from single-site prime densities.

```js
function sample(X,W){
 const s=new Uint8Array(X+1),p=[], rows=[];
 for(let i=2;i*i<=X;i++)if(!s[i])for(let j=i*i;j<=X;j+=i)s[j]=1;
 for(let i=3;i<=X;i+=2)if(!s[i])p.push(i);
 const g=p.slice(1).map((q,i)=>(q-p[i])/2);
 let row=Int32Array.from(g),out=[];
 for(let d=0;d<=511;d++){
  const P=d+1;
  if((P&(P-1))===0){
   let n=0,gate=0,bad=0,cap=0,two=0,x=false,y=false,z=false,example={}, by={},twos=[];
   for(let i=0;i+W<=row.length;i++){
    let m=0,odd=0;for(let j=0;j<W;j++){const v=row[i+j];if((((p[i+j]^p[i+j+P])>>>1)&1)!==(v&1))throw Error("residue identity");odd+=(v&1);m=Math.max(m,v);}
    n++;
    if(m<=2)cap++;
    if(odd===0){
      gate++;
      let k='';for(let j=0;j<W;j++)k+=String((p[i+j]>>>1)&1);const C=by[k]??=([]);let record=[i,p[i],Array.from(row.slice(i,i+W))];
      if(m>2){C[2]??=record;}
      if(m>2){bad++;if(!example.hot)example.hot=[i,p[i],m,Array.from(row.slice(i,i+W))];}
      else {
        let v=0;for(let j=0;j<W;j++)if((j&(W-1))===j)v^=row[i+j]/2;
        if(v){C[1]??=record;twos.push([k,record]);two++;if(!example.two)example.two=[i,p[i],Array.from(row.slice(i,i+W))];}
        else{C[0]??=record;if(!example.zero)example.zero=[i,p[i],Array.from(row.slice(i,i+W))];}
      }
    }
   }
   out.push({d,n,gate,cap,bad,two,example,same:Object.entries(by).find(([k,v])=>v.every(Boolean)&&v.length===3&&v[0]&&v[1]&&v[2])??Object.entries(by).find(([k,v])=>v[0]&&v[1]),twos:twos.slice(0,6)});
  }
  for(let i=0;i+1<row.length;i++)row[i]=Math.abs(row[i]-row[i+1]);row=row.subarray(0,row.length-1);
 }
 return out;
}
const audit=sample(2000000,8), checksum=x=>x.map(o=>[o.d,o.gate,o.bad,o.two].join(":")).join(",");
if(checksum(audit)!=="0:73:73:0,1:749:745:0,3:607:570:20,7:640:448:62,15:611:170:64,31:611:42:5,63:673:5:2,127:733:0:0,255:720:0:0,511:609:0:0")throw Error("audit");
if(audit[3].same[0]!=="10010010"||audit[3].same[1].map(x=>x[1]).join()!=="149159,16231,609527")throw Error("match");
```

## Stronger: identical full mod-eight tape, one live sign difference

At starts **67679** and **100447**, the entire eleven-prime tape has the same residues modulo eight, represented by ((p−1)/2 mod 4) as 31212232310. At depth seven the three cells are respectively (2,0,2) and (0,0,2); two more folds give 0 and 2. Because initial half-gaps agree modulo four, the discrepancy is in signed comparisons, not in a hidden initial residue. Under signed left-minus-right, an integer fold differs modulo four from that signed operation by 2 exactly when the comparison is negative and odd. Propagate these correction bits by Pascal XOR, keeping only positions j submask of the remaining depth. **Exactly one live correction bit differs**, at depth 2, offset 0, relative to the two cones. This is an actual-prime witness for one indispensable comparison bit even when all mod-eight residues and both final caps are supplied. It does not assert that a single bit suffices in every cone.

At width four and depth seven, starts 33053 and 983317 also have identical full mod-eight tapes (230111032301) and capped apices 0 and 2, but seven live comparison bits differ. The live sign count and its XOR are distinct quantities.

```js
function oneCarry(X){
const bad=new Uint8Array(X+1),p=[];for(let i=2;i*i<=X;i++)if(!bad[i])for(let j=i*i;j<=X;j+=i)bad[j]=1;
for(let i=3;i<=X;i+=2)if(!bad[i])p.push(i);
const rows=[Int16Array.from(p.slice(1).map((q,i)=>(q-p[i])/2))];
for(let d=1;d<=14;d++){const a=rows.at(-1), b=new Int16Array(a.length-1);for(let j=0;j<b.length;j++)b[j]=Math.abs(a[j]-a[j+1]);rows.push(b);}
const out=[];
for(let d of [1,3,7])for(let w=2;w<=7;w++){
 const r=d+w-1, hits=new Map();let best=null;let bestPop=1e9;
 let pos=[];for(let k=1;k<=r;k++)for(let j=0;j<=r-k;j++)if(((r-k)&j)===j)pos.push([k,j]);
 for(let i=0;i<rows[r].length;i++){
  if(rows[r][i]===1||!rows[d].subarray(i,i+w).every(v=>v===0||v===2))continue;
  let key="";for(let j=0;j<r+2;j++)key+=String((p[i+j]>>>1)&3);
  let M=0n;for(let k=0;k<pos.length;k++){const [t,j]=pos[k];const z=rows[t-1][i+j]-rows[t-1][i+j+1];if(z<0&&(z&1))M|=1n<<BigInt(k);}
  const side=rows[r][i]/2;let pair=hits.get(key);if(!pair)hits.set(key,pair=[[],[]]);
  for(let [idx,m] of pair[side^1]){let x=m^M,n=0,loc=[];for(let k=0;k<pos.length;k++)if((x>>BigInt(k))&1n){n++;loc.push(pos[k]);}
   if(n<bestPop){bestPop=n;best=[d,w,key,p[idx],p[i],loc,[rows[r][idx],rows[r][i]],Array.from(rows[d].subarray(idx,idx+w)),Array.from(rows[d].subarray(i,i+w))];}}
  if(bestPop===1)break;
  pair[side].push([i,M]);
 }
 if(best)out.push(best);
}
return out;}
const p=oneCarry(2000000).find(x=>x[0]===7&&x[1]===3);
if(JSON.stringify(p)!=='[7,3,"31212232310",67679,100447,[[2,0]],[0,2],[2,0,2],[0,0,2]]')throw Error("one live carry");
```
