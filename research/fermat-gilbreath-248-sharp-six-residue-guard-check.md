# The combined 248-gap guard has a sharp six-residue reference check

In the combined synthetic envelope of [Cauchy and Littlewood](https://github.com/eliottcassidy2000/math/blob/74f8cc3e64fa3a05bb5c98dd1fe438aa1a4079ec/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md), the 143-cell guard needs only **one weighted interval modulo 6**, not modulo 8, if the goal is guard safety rather than certifying all three exact heights. Moreover **no centered linear check modulo any integer below 6** certifies this actual row, with any coefficients (even signed or sparse). This is a modulus result, not a lower bound on the coefficient ceiling for raw integer answers or an arbitrary larger modulus.

## The smaller modular check

Use the interval +16…+98, weights 1,3,1 at +16,+41,+98 and 6 everywhere else. The actual weighted sum is 2008. In the combined height model all deviations are multiples of four. Subtract the reported weighted sum from 2008, divide by four, then reduce mod 6 (equivalently compare the raw sum with 2008 mod 24).

Let d_j be the actual minus candidate height divided by 4. The three relevant deficits lie in {0,1}, {0,…,5}, {0,1}, respectively. Zero residue forces d_16=d_98=0 by reduction mod 3, then forces d_41 even. The +41 height can be **22, 14, or 6**, rather than just 22. The shared-input replay below shows all 271 eligible guard cells in the original strip pass even with all other sites free in the combined envelope. This checks the exact stepped guard with overlapping parents evaluated on the same assignment. None of the allowed synthetic completions need be a consecutive-prime row.

## No smaller residue modulus works

Take the coefficients on the six marked sites as arbitrary residues; changes at all other sites are zero in these witnesses. Let A be the joint drop (+16,+17) to (2,4), B the joint drop (+40,+41,+42) to (4,2,0), and C the drop +98 to 0. The known [eight-row replay](https://github.com/eliottcassidy2000/math/blob/74f8cc3e64fa3a05bb5c98dd1fe438aa1a4079ec/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md#exact-lower-and-upper-certificates) shows every nonempty combination of A,B,C is unsafe. More generally, C can be combined with arbitrary drops at the three early sites of B without fixing its depth-173 failure: +97 stays 6 and its difference with +98 remains 6.

- For modulus 2, 3 or 5, a nonzero coefficient on any of the three B sites has full additive order. That site's deficit spans a complete set of residues, so some allowed single-site B drop cancels the checksum of C. If all three coefficients are zero, B alone is unsafe with reference checksum.
- For modulus 4, any odd B coefficient gives the same cancellation. Otherwise let a,b,c denote the checksums of A,B,C. Then b=2, or else B alone collides. Also c must be odd, since C or B+C would otherwise collide. If a=0, A collides; if a=2, A+B collides. If a is odd, a+c is even, so one of A+C or A+B+C collides. Modulus 1 is trivial.

Thus 6 is sharp. In particular this does not conflict with the prior sharp modulus 8 for **exact pinning**: the six-residue check intentionally identifies several possible +41 heights as equivalent for the guard.

## Standalone replay (JavaScript)

```js
const report=(()=>{
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=120,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");


const UP=new Set([4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61]);
const wide=new Set([40,41,42]);
const a0=x.map((h,i)=>{const j=i+L;
 if(j===16||j===98)return [h];
 if(j===41)return [22,14,6];
 if(h===0||h===4)return [h,4-h,...(UP.has(j)?[8]:[])];
 if(wide.has(j))return Array.from({length:1+Math.floor(h/4)},(_,k)=>h-4*k);
 return h>4?[h,h-4]:[h];
});
const Z=Math.max(...x), nd=Array(Z+1),ind=Array(Z+1).fill(x.length),M=Array.from({length:Z+1},(_,i)=>i),map=new Map(),cache=new Map();
function intern(i,words){if(words.every(v=>v===words[0]))return words[0];
const k=i+":"+words.join();if(map.has(k))return map.get(k);const t=nd.length;
nd.push(words);ind.push(i);M.push(Math.max(...words.map(z=>M[z])));map.set(k,t);return t;}
function diff(a,b){if(a===b)return 0;if(a>b)[a,b]=[b,a];if(b<=Z)return b-a;
const k=a+":"+b;if(cache.has(k))return cache.get(k);const i=Math.min(ind[a],ind[b]);
const t=intern(i,a0[i].map((_,j)=>diff(ind[a]===i?nd[a][j]:a,ind[b]===i?nd[b][j]:b)));cache.set(k,t);return t;}
const cap=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const y=a0.map((v,i)=>intern(i,v));
let checks=0;
for(let d=0;d<=64;d++){
 for(let i=d;i<y.length;i++){const j=i+L;if(d>=cap(j)&&d<=Math.max(cap(j),cap(j-1))){checks++;if(M[y[i]]>4)throw Error([j,d,M[y[i]]]);}}
 for(let i=y.length-1;i>d;i--)y[i]=diff(y[i],y[i-1]);
}
const actual=x.slice(16-L,99-L).reduce((s,h,i)=>s+h*({16:1,41:3,98:1}[i+16]??6),0);
if(actual!==2008)throw Error(actual);
return {checks, nodes:map.size};
})();
console.log(report); // {checks:271, nodes:48834}
```
