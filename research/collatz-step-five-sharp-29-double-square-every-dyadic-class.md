# Sharp 29-step square rival at the first depth-64 chord, on every dyadic class

At the [first live depth-64 raw square chord](./collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md), the sharp length of a fresh smaller square rival is **29 inverse shortcuts**. This holds in the strong existence sense: every one of the 74,130 prescribed depth-64 dyadic survivor classes contains infinitely many seeds with both squares and that 29-step rival. No seed in those classes admits a shorter square rival at this landing. The search uses the actual chord root, not merely the availability of a raw square in the same dyadic class.

## Finite exclusion through 28

At step five set n=(32q²−85)/113 and y=(81q²+85)/113. Here q is odd and q≡±18 mod 113. The main predecessor of y is odd. A shortest fresh square rival is odd: an even square starts with two halvings and can be replaced by the resulting smaller square, with the same final edge. An odd square starts in the forward parity pattern 101, so the reverse word starts 0 and ends 101.

A reversed prefix of length j with s odd inverses has source (81·2^j q²+B)/(113·3^s). If 3^min(4,s) does not divide B, reject. For s>4 the remaining congruence on q² mod 3^(s−4) requires a square residue, tested by its valuation and unit mod 3. This is a test on the actual chord root. If all-odd continuation through the remaining budget cannot make the source slope contract, reject; at the final word test the square source mod 8 as well. For expanding slopes a smaller source would require n≤348,918 throughout lengths ≤29, far below the least depth-64 seed; this bound is the maximum of 32(3^L−2^L)/(81·2^L−32·3^s) over strictly expanding coefficients, rounded down. The sole fresh equal-slope word was excluded in the previous note.

The exact replay leaves no candidate through 26. At 27 and 28 it leaves exactly one each. After clearing square factors:
- At 27 the equation is X²−226Y²=1,544,487,262. The prime 449 divides the right side once and 226^224≡−1 mod 449, so this norm is impossible.
- At 28 the equation is X²−339Y²=2,445,279,757, with Y divisible by 3^7. Reduce the positive real embedding by 97970+5321√339. The balanced fundamental interval bounds |Y|≤594,430; the only hits are 1979516±107479√339. The unit orbit modulo 27 has Y-coordinates {1,8,9,18,19,26} on either ray. In particular Y is never 0 mod 27.

## The sole 29-step word and its simultaneous lifts

Reading from the landing backwards, the word is `00001010101011111111111111101`. Its norm is
```
X²−226Y²=15185873998,   X=2^15 q,  Y=3^8 w,
```
where w is the square rival's root. The unit ε=451+30√226 reduces the two positive rays to 783352±51459√226. On the plus ray, the conditions q and w odd and Y divisible by 3^8 are selected by the exponent conditions j≡15534 mod 16384 and j≡298 mod 2187. On the minus ray they are j≡850 mod 16384 and j≡1889 mod 2187. These give j≡17382574 or 18449234 mod 35831808 respectively. The norm mod 113 forces q≡±18 mod 113 automatically whenever X is divisible by 2^15.

These exponent classes still have **full odd dyadic freedom in q**. Write η=ε^35831808=U+V√226. The Pell coefficient has v₂(V)=15: v₂(30)=1, doubling adds one since the scalar component is odd, and odd powers preserve the valuation. Also U≡1 mod 4 and v₂(U−1)=2v₂(V) by the norm equation. Advancing by η^t changes q by
```
(U_t−1)q + (226 V_t/2^15)Y .
```
Here Y stays odd, and the second term has the strictly smaller valuation 1+v₂(t). Thus the exponent parameter maps isometrically onto the odd q residues after removing the fixed parity. Any specified depth-64 dyadic class has a compatible odd root congruence, and every one of its odd chord-root residues is therefore attained by a Pell exponent progression. Increasing the exponent within that progression ensures the contracting rival is positive and smaller. Integral inverse-word roots enforce all intermediate parities, and the first reverse edge is even. No separate local choices are made for the seed and rival.

## Reverse-word replay and exact norm controls

```js
const results=(()=>{
function probe(H){
 const P=Array.from({length:H+5},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
 const ps=[2,3,5,7,11,13,17,19,23,31,37,43,61,73,97,113,127,131,151,181,199,223,251,271];
 const tables=ps.map(p=>{const m=p*p;const sq=[...new Set(Array.from({length:m},(_,i)=>i*i%m))];const qs=[...new Set(Array.from({length:m},(_,i)=>i).filter(i=>p===2?i%2:p===113?[18,95].includes(i%p):true).map(i=>i*i%m))];return [m,sq,qs];});
 const veto=(A,B,C)=>{const gd=(a,b)=>b?gd(b,a%b):a<0n?-a:a;const g=gd(A,gd(B,C));A/=g;B/=g;C/=g;
 for(const [m,T,V] of tables){const q=BigInt(m),a=Number(A%q),b=Number(B%q),c=Number((C%q+q)%q),S=new Uint8Array(m);for(const h of V)S[a*h%m]=1;
 if(!T.some(z=>S[(b*z+c)%m]))return m;
 }return {A:A.toString(),B:B.toString(),C:C.toString()};};
 const counts=[];for(let K=20;K<=H;K++){
 let nodes=0,norm=0,audit={},survivors=[];
 const tail="101";
 function visit(n,s,C,w){
  nodes++;
  if(Q[K]*81n>32n*P[s+K-n])return;
  if(C%P[Math.min(4,s)])return;
  if(s>4){
   let b=-C/P[4],j=0;while(j<s-4&&b%3n===0n){b/=3n;j++;}
   if(j<s-4&&(j%2||((b*Q[n]%3n+3n)%3n)!==1n))return;
  }
  if(n===K){const D=113n*P[s];if(((C*D%8n+8n)%8n)!==1n)return;
   norm++;const v=veto(Q[n]*81n,D,-C);
   if(typeof v==="number")audit[v]=(audit[v]??0)+1;else survivors.push({w,n,s,...v});
   return;
  }
  const e=n===0?"0":n>=K-3?tail[n-(K-3)]:"01";
  for(const b of e){if(b==="0")visit(n+1,s,2n*C,w+b);else visit(n+1,s+1,2n*C-113n*P[s],w+b);}
 }
 visit(0,0,85n,"");counts.push({K,nodes,norm,audit,survivors});
 } return counts;
}
return probe(29);
})();
if(results.map(x=>x.norm).join()!=="0,0,0,0,0,0,0,1,1,1")throw Error(JSON.stringify(results));
console.log(results);
const sq=(D,N,B)=>{const a=[];for(let y=0;y<=B;y++){const n=N+D*y*y,x=Math.floor(Math.sqrt(n));if(x*x===n)a.push([x,y]);}return a;};
if(JSON.stringify(sq(339,2445279757,594430))!=="[[1979516,107479]]"||
   JSON.stringify(sq(226,15185873998,123100))!=="[[783352,51459]]")throw Error("Pell bounds");
const clock=(D,U,V,x,y,M,hit)=>{
 const mod=z=>(z%M+M)%M;x=mod(x);y=mod(y);const a=x,b=y;let k=0,h=[];
 do{if(hit(x,y))h.push(k);[x,y]=[mod(U*x+D*V*y),mod(V*x+U*y)];k++;}while(x!==a||y!==b);return [k,h];};
for(const [s,e2,e3] of [[1n,15534,298],[-1n,850,1889]]){
 if(clock(339n,97970n,5321n,1979516n,s*107479n,27n,(_,y)=>!y)[1].length)throw Error("28");
 const a=clock(226n,451n,30n,783352n,s*51459n,65536n,(x,y)=>x===32768n&&y%2n===1n);
 const b=clock(226n,451n,30n,783352n,s*51459n,6561n,(_,y)=>!y);
 if(JSON.stringify(a)!==JSON.stringify([16384,[e2]])||JSON.stringify(b)!==JSON.stringify([2187,[e3]]))throw Error("29");
}
```
This resolves the first raw-chord landing in the depth-64 corridor, not descent on arbitrary positive seeds.
