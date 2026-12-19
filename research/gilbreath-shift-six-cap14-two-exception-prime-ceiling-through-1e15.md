# Shift six: no row-zero-cold common first hit above depth five through 10^15 with two exceptional gaps

Assume ordinary consecutive-prime gaps are at most 14, with at most two above 8 in the joint dependency cone. Two marked columns are six prime indices apart, both binary at row zero. Then on blocks of primes at most 10^15 their common positive first hot depth, if any, is at most **five**.

The [bounded seam ceiling](cauchy-gilbreath-shift-six-all-depth-cap-twelve-ceiling.md) bounds such a depth by 12 even without the two-exception condition. The exact [two-exception word table](cauchy-gilbreath-row-zero-cold-shift-six-depth-twelve.md) leaves only depth 12 beyond depth five, with exactly four admissible words. Extending the finite primality certificate from 10^12 to 10^15 rules out all four, even allowing prime interlopers.

| Span | Translations surviving through prime 37 | Surviving through prime 127 | All sites pass base-two strong test |
|---:|---:|---:|---:|
| 108 | 16,649,553 | 33,374 | 0 |
| 110 | 22,080,816 | 41,228 | 0 |
| 108 | 22,121,822 | 44,248 | 0 |
| 110 | 29,431,023 | 54,498 | 0 |

The three columns of counts use starts strictly greater than 127 and require the last site at most 10^15. Every smaller odd prime start is checked directly. Each required site rejected by the strong test is provably composite; passing the test is not used to prove primality. Integer residues and translated offsets stay below 2^53, and modular exponentiation uses exact BigInt arithmetic.

The at-most-two scope is necessary for this ceiling: the unrestricted bounded seam admits other candidate depths and words. This remains a finite translated prime result, not the unrestricted prime-2 wall.

```js
const assert=x=>{if(!x)throw Error("audit")};
const small=[2,3,5,7,11,13,17,19,23,29,31,37];
function words(s,d){
 const n=s+d+1,W=[],a=[],H=[0],P=small.filter(p=>p<=n+1);
 function go(j,l,row){
  if(j===n){W.push([a.slice(),H.slice()]);return;}
  for(let g=1;g<=((j===0||j===s)?1:7);g++){
   if(g>4&&l===2)break;
   const y=H.at(-1)+2*g;
   if(P.some(p=>H.length>=p-1&&new Set([...H.map(x=>x%p),y%p]).size===p))continue;
   const rr=[g];let bad=false;
   for(let k=1;k<=j;k++){const h=Math.abs(row[k-1]-rr[k-1]),i=j-k;rr.push(h);
    if((i===0||i===s)&&k<=d&&((k===d)!==(h>1))){bad=true;break;}}
   if(bad)continue;
   a.push(g);H.push(y);go(j+1,l+(g>4),rr);H.pop();a.pop();
  }
 }
 go(0,0,[]);return W;
}
function wall(a){let r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return r;}
function base2(n){
 const N=BigInt(n);let d=N-1n,s=0;
 while((d&1n)===0n){d>>=1n;s++;}
 let x=1n,a=2n;while(d){if(d&1n)x=x*a%N;a=a*a%N;d>>=1n;}
 if(x===1n||x===N-1n)return true;
 for(let k=1;k<s;k++){x=x*x%N;if(x===N-1n)return true;}return false;
}
function test(H,X){const S=H.at(-1),cs=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
 function ok(p){const a=new Uint8Array(p).fill(1);for(const h of H)a[(p-h%p)%p]=0;return a;}
 let A=[0],M=1;
 for(const p of small){const a=ok(p),B=[];for(const x of A)for(let i=0;i<p;i++){const y=x+i*M;if(y<=X-S&&a[y%p])B.push(y);}M*=p;A=B;}
 const ds=cs.map(ok);let total=0,pass=0,pseudo=0,ex=[];
 for(const a of A)for(let x=a;x+S<=X;x+=M){if(x<=127)continue;total++;
  let j=0;while(j<cs.length&&ds[j][x%cs[j]])j++;if(j<cs.length)continue;pass++;
  if(H.every(h=>base2(x+h))){pseudo++;ex.push(x);}}
 return {S,total,pass,pseudo,ex};
}
function prime(x){
 if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;
}
const W=words(6,12);
if(W.length!==4)throw Error("word count");
for(const [w,H] of W){
 const r=test(H,1e15);if(r.pseudo)throw Error("candidate");
 for(let p=3;p<=127;p+=2)if(H.every(h=>prime(p+h)))throw Error("small start");
 console.log(w,r);
}
```
