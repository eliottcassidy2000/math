# Cubic moment library: 33 disjoint slots are globally sharp

The [24-mark optimum](https://github.com/eliottcassidy2000/math/blob/7458c687090e9b47ef60a9693a0433c031c175f4/research/heraclitus-prouhet-cubic-24-mark-disjoint-writable-window-33.md) gave 33 slots with disjoint writable supports but left open whether spending more marks helped. **No library fits in 32 slots, even with more marks and even if it only needs to work in radix two.**

Every switch is a polynomial with coefficients in {−1,0,1}, preserving positional moments through degree three, so (z−1)^4 divides it. We call a library universal if the divided jumps have gcd one at every integer radix b≥2. All occupied positions must be disjoint between switches.

At b=2, some switch P must have P(−1)≠0, since otherwise all original and divided jumps would be divisible by 3. Its signed difference of even counts is a nonzero multiple of eight. Every nonzero switch needs at least four sites per side, by Newton identities. Thus a 32-slot library has either two switches and at least eight sites per side in P (at most 12), or three switches with exactly 16+8+8 marks. Four switches cannot fit. One switch cannot work even in radix two: its signed binary value cannot be ±1, since for a nonzero difference with leading term ±2^h to be ±1 every smaller site must have the opposite sign, contrary to balanced cardinality and preservation of the first moment. In the two or three switch case the parity imbalance is therefore exactly eight, after choosing the sign.

Here is the census. Write the positive and negative sides of P as having m sites each. If f of the used evens are negative, and g of the used odds are positive, then f+g=m−8. There are m+f−g used evens and m−f+g used odds. Match the signed moment triples from these two shores, then search only unused positions for the other switches. For the 3-switch case, after finding a 4-vs-4 switch its support must be exactly the complement of the other 4-vs-4 switch in the 16 unused sites.

There are **464** candidate two-switch incidences in the 32-slot window, counting once per choice of distinguished parity switch and identifying independent signs. None passes the radix-two gcd test. In fact the two Mersenne probes 7 and 31 suffice: 190 incidences have a common factor 7 but not 31, two have 31 but not 7, and 272 have both. There are zero three-switch layouts even before the gcd test. Padding any smaller window to 32 preserves the obstruction. Thus the 33-slot construction above is globally optimal. Its small switch uses steps (2,6,8,10), shifted by three; the large switch uses (1,7,11,13). The divided jumps are coprime in every base by cross-step coprimality. This is an integer-layout result, not a prime estimate.

## Exact replay
```js
const run=(n)=>{
const state={one:{},two:{},gcd:{}};
// For signed sums through n=32 the packed key is used with wider, carry-safe fields below.
const w=Array.from({length:n},(_,i)=>i+2048*i*i+2048*65536*i*i*i);
const B=Array.from({length:n},(_,i)=>1n<<BigInt(i)),E=B.filter((_,i)=>i%2===0),O=B.filter((_,i)=>i%2===1),all=(1n<<BigInt(n))-1n;
function each(L,k,fn,i=0,mask=0n,key=0){if(!k){fn(mask,key);return}for(let j=i;j<=L.length-k;j++){let [u,x]=L[j];each(L,k-1,fn,j+1,mask|u,key+x);}}
const vals=new Map(B.map((b,i)=>[b,w[i]]));function list(x){const t=[];while(x){const b=x&-x;x^=b;t.push([b,vals.get(b)]);}return t}
function gcd(x,y){if(x<0n)x=-x;if(y<0n)y=-y;while(y)[x,y]=[y,x%y];return x;}
function qs(L,k,fn){const map=new Map();each(L,k,(V,a)=>{const K=map.get(a);if(K){for(const W of K)if(!(V&W))fn(V,W);K.push(V)}else map.set(a,[V]);});}
for(let m=8;m<=Math.floor(n/2)-4;m++)for(let f=0;f<=m-8;f++){
const g=m-8-f,h=m+f-g,l=2*m-h;const M=new Map();
each(E.map(b=>[b,vals.get(b)]),h,(V,a)=>each(list(V),f,(F,b)=>{let k=a-2*b;const J=M.get(k),P=[V,F];if(J)J.push(P);else M.set(k,[P]);}));
each(O.map(b=>[b,vals.get(b)]),l,(W,c)=>each(list(W),g,(G,d)=>{const J=M.get(c-2*d);if(!J)return;for(const [V,F] of J){
const P=(V^F)|G,N=(W^G)|F, D=all^(V|W),L=list(D);
for(let k=4;k<=L.length/2;k++){let key=m+','+k;let s=state.one[key]??=[0,0,0,[]];s[0]++;qs(L,k,(X,Y)=>{s[1]++;const t=gcd(P-N,X-Y);state.gcd[t]=(state.gcd[t]||0)+1;if(t===1n){s[2]++;if(s[3].length<8)s[3].push([P,N,X,Y].map(String));}});}
if(L.length===16){let s=state.two[m]??=[0,0,0,[]];s[0]++;const Z=new Map();qs(L,4,(X,Y)=>{const K=D^(X|Y);for(const [U,V] of Z.get(K)||[]){s[1]++;if(gcd(gcd(P-N,X-Y),U-V)===1n){s[2]++;if(s[3].length<8)s[3].push([P,N,X,Y,U,V].map(String));}}const J=Z.get(X|Y);if(J)J.push([X,Y]);else Z.set(X|Y,[[X,Y]]);});}
}}));
}
return state};
const r=run(32);
const tally=Object.values(r.one).reduce((s,x)=>s+x[1],0);
if(tally!==464 || Object.values(r.one).some(x=>x[2]) || Object.values(r.two).some(x=>x[1]))throw Error("32-slot census");
const bins=[0,0,0,0];
for(const [k,count] of Object.entries(r.gcd))bins[(BigInt(k)%7n===0n?1:0)+(BigInt(k)%31n===0n?2:0)]+=count;
if(String(bins)!=="0,190,2,272")throw Error("two-probe census");
console.log(r);
```
The packed moment key is exact: the possible differences in the first moment are smaller than 2048 in absolute value, and then the remaining differences in the second moment are smaller than 65536. All packed keys fit exactly in JavaScript's safe-integer range. Binary radix values use BigInt.
