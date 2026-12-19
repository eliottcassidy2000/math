# Pinning the outer gaps and span raises first-hit bit distance from 7 to 12

Suppose two absolute-difference triangles share the adjacent direction signs, including ties, and have the same top row modulo 2^q. The XOR difference of their next-bit planes is exactly a [binary Steinhaus triangle](https://math.colgate.edu/~integers/s100/s100.pdf): each gate acts on both inputs by the same integer signed difference, and dividing their difference by 2^q and reducing mod 2 removes the signs. At a shared tie both operands have zero difference within their respective rows, so either common sign gives the same result. This holds for any q≥1.

Without further pins the classical minimum nonzero Steinhaus weight is n, with the three boundary words for n≥4. This explains the [seven-cell right-boundary obstruction](./hardy-gilbreath-width-seven-transcript-selected-second-bit-bank.md) without a prime scan. For fixed *outer gaps and total span*, the difference seed has zero outer coordinates and even Hamming weight, because the integer differences of half-gaps sum exactly to zero. At n=7 the remaining five slots have 15 nonzero even seeds, with weight enumerator
`7z^12 + 3z^14 + 4z^16 + z^18`.
This is checked directly by repeatedly XORing adjacent bits in each of those 15 seeds. Thus under these pins **either the whole next-bit plane agrees, or at least 12 cells change**. This does not exclude zero-distance aliases at larger caps, or replace the first-hit test by parity.

## Actual attainment and bounded-wheel replay

The first positive hot depth differs in these two actual consecutive-prime windows:
```
283222061: 1,2,3,4,8,1,5   first hot depth 4
 43778321: 1,2,3,4,6,3,5   never hot through depth 6
```
Their ordinary span is 48, both outer gaps agree, and both full sign and parity transcripts agree. Their second-bit distance is 12. Trial division verifies the entire interval from each start, including every interloper. Thus on this pair, up to five lies can be corrected by reading different cells with differing bits, while six lies defeat all 28 reads. For a general bank, erasures and lies are correctable if the bank retains distance greater than 2t+e between differing first-hit labels.

The concatenated sign, parity, end-gap and span key gives no ambiguity at ordinary cap 14 with at most two gaps above eight among wheel-admissible length-seven words. At ordinary caps 16 and 18 there are respectively seven and nine unordered differently labeled pairs, all distance 12. This sharpening uses the extra numerical pins and therefore does not contradict [the cap-18 no-pin alias](https://github.com/eliottcassidy2000/abstract-structures/blob/debc6c985fbab4ba2860a27804afa0c98552fd18/abstract-concepts/gilbreath-width-seven-transcript-bank-cap-18-break.md). Nor is it a claim that all admissible words occur as prime gaps.

```js
function word(w) {
  let a=w.slice(), sg=0, bits=0, pos=0, d=0;
  while (a.length) {
    if(d && !pos && a[0]>1)pos=d;
    for(const x of a)bits=bits*2+((x>>1)&1);
    for(let i=1;i<a.length;i++)sg=3*sg+1+Math.sign(a[i]-a[i-1]);
    a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));d++;
  }
  return [sg,bits,pos];
}
function certify(cap){
  const groups=new Map(), w=[], B=[0], residues=[3,5,7];
  function go(k,s){
    if(w.length<7){
      for(let x=1;x<=cap;x++){
        if(k+(x>4)>2)continue;
        B.push(2*(s+x));
        if(residues.every(p=>new Set(B.map(b=>b%p)).size<p)){
          w.push(x);go(k+(x>4),s+x);w.pop();
        }
        B.pop();
      }
      return;
    }
    const [sg,bits,pos]=word(w);
    const parity=w.reduce((s,x)=>2*s+x%2,0);
    const key=[sg,parity,w[0],w[6],s].join(",");
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push([bits,pos]);
  }
  go(0,0);let pairs=0;
  for(const a of groups.values())for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){
    if(a[i][1]===a[j][1])continue;
    let x=a[i][0]^a[j][0], wt=0;
    while(x){x&=x-1;wt++}
    if(wt!==12)throw Error("wrong distance");
    pairs++;
  }
  return pairs;
}
if(certify(7)!==0 || certify(8)!==7 || certify(9)!==9)throw Error("wrong count");
const hist={};
for(let x=2;x<64;x+=2){
 const wt=v=>{let s=0;while(v){v&=v-1;s++}return s;};
 if(wt(x)%2)continue;
 let v=x,w=0;
 for(let n=7;n;n--){w+=wt(v);v=(v^(v>>1))&((1<<(n-1))-1);}
 hist[w]=(hist[w]||0)+1;
}
if(JSON.stringify(hist)!=='{"12":7,"14":3,"16":4,"18":1}')throw Error("wrong spectrum");
function prime(n){
 if(n<2)return false;
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;
 return true;
}
for(const [p,bits] of [[283222061,[1,2,3,4,8,1,5]],[43778321,[1,2,3,4,6,3,5]]]){
 const B=[0];for(let x of bits)B.push(B.at(-1)+2*x);
 for(let i=0;i<=48;i++)if(prime(p+i)!==B.includes(i))throw Error("prime certificate");
}
```
