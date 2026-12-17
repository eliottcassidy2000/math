# All-lift fresh joins in the 59 depth-30 no-111 Collatz cylinders

Take the [59 length-30 parity cylinders](https://github.com/eliottcassidy2000/math/blob/4a19181a4058de04edf17577e92d1ec3fcb3340f/research/fermat-collatz-no-111-nondescending-lift-sharp-growth.md) for which every positive seed stays strictly above its original height at all 30 positive times and no word contains 111. At landings 1 through 30, test every fresh inverse path: its first edge backwards must differ from the incoming edge of the named seed. The inverse source must be positive and strictly smaller than the seed. This tests smaller joins on the same seed before its first drop, not a count of affine slope surrogates. It does not require the inverse source to be a square.

* Exactly 15 cylinders are covered by even one inverse step, and no other cylinder has a hit within six inverses.
* In **each of the remaining 44** cylinders, seven through nine inverses cover exactly 10/81 of lifts: x=8 mod 9 or x=40 mod 81. No exceptions at the least positive lifts.
* Ten and eleven inverses cover exactly 112/729 of lifts in each of the 44, again with no isolated exceptions or late-starting rays in the accepted classes.
* The least unserved seed at all these budgets is **31,973,371**. This is not an unserved seed without the horizon restrictions. Nothing here extends the fixed-Pell third-square-join cutoff.

These quantifiers are over actual positive integers. At every available landing, the inverse test tracks one residue of the original seed, then solves the two height inequalities on that same ray. It therefore has a different scope from the [large-seed census](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md) and from counting independently possible reverse tapes.

## Two direct identities and one late witness

All the depth-30 words start with 1101. At landing 1 or 4 apply the reverse word 0011111 (even inverse twice, then odd inverse five times). The resulting smaller sources are respectively (64x-49)/81 and (8x-1)/9. The forward incoming branches at both landings are odd, so the even first inverse is fresh. The integrality conditions are exactly x=40 mod 81 and x=8 mod 9. Both allowed sources are strictly between 0 and x on their least positive eligible seeds and all larger ones. This explains the first 10/81 without a search; the exhaustive replay proves that no other source increases coverage through nine inverses.

At ten inverses the same shared selection applies across all 44 cylinders. In addition to the two previous residue tests, accept these 22 classes modulo 729:
```
50 60 131 141 148 212 222 273 293 303 374 384 455 465 536 546 592 617 627 698 706 708
```
For example, x=36,539,195,387 has residue 50 mod 729 and meets the smaller source 28,870,475,367 at landing 4, the integer 61,659,892,217. The reverse word is 0011110111 and this seed is unserved through nine inverses.

## Exact finite replay over infinite rays

Write x=r+2^N z. Every reverse node represents its current endpoint as B+A w on a progression z=z0+3^k w. The even inverse is 2y. The odd inverse (2y-1)/3 is integral on the whole progression, nowhere, or on exactly one child w=w0 mod 3. Its integer value is automatically odd. Reject the incoming forward branch at the first inverse, and consider every other branch through R. A candidate is a genuine positive smaller source exactly when
```
1 <= B+A w
1 <= r+2^N(z0+3^k w)-(B+A w).
```
Intersect the two integer half-lines with w>=0, restrict to each leaf z mod 3^R, and take the union of intervals there. In particular a covered first parameter proves nothing about later parameters unless the interval actually extends to infinity; the implementation checks the whole interval. A positive source guarantees positivity of its subsequent forward trajectory. The forward enumeration only retains parity prefixes whose multipliers exceed one; a residue at the next depth comes from the two dyadic lifts of its parent. These steps are exhaustive for the stated horizon.

```js
function run(N,R){
 const pow3=Array.from({length:R+1},(_,i)=>3**i),D=1n<<BigInt(N),out=[];
 function test(r,bits){
 const Q=BigInt(pow3[R]), bank=Array.from({length:Number(Q)},()=>[]);
 const ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;let y=r,a=D;
 function add(A,B,z,k){
  let step=pow3[k],X=D*BigInt(step)-A,BX=r+D*BigInt(z)-B;
  let lo=ceil(1n-B,A),hi=null;if(lo<0n)lo=0n;
  if(X>0n){const x=ceil(1n-BX,X);if(x>lo)lo=x;}
  else if(X===0n){if(BX<1n)return;}
  else {hi=-ceil(1n-BX,-X);if(hi<lo)return;}
  const S=Q/BigInt(step);
  for(let v=z,w=0n;v<bank.length;v+=step,w++){
   const lv=w>=lo?0n:ceil(lo-w,S),hv=hi===null?null:-ceil(w-hi,S);
   if(hv===null||hv>=lv)bank[v].push([lv,hv]);
  }
 }
 function rev(d,A,B,z,k,first){
  if(d)add(A,B,z,k);if(d===R)return;
  if(d||first!==0)rev(d+1,2n*A,2n*B,z,k,first);
  if(d||first!==1){
   const a=A%3n,b=((2n*B-1n)%3n+3n)%3n;
   if(!a){if(!b)rev(d+1,2n*A/3n,(2n*B-1n)/3n,z,k,first);}
   else{let w=0n;while((2n*a*w+b)%3n)w++;
    rev(d+1,2n*A,(2n*(B+A*w)-1n)/3n,z+pow3[k]*Number(w),k+1,first);}
  }
 }
 for(let j=1;j<=N;j++){
  const p=Number(bits[j-1]);a=a*(p?3n:1n)/2n;y=(y*(p?3n:1n)+BigInt(p))/2n;
  rev(0,a,y,0,0,p);
 }
 let whole=0, partial=0, different=0, least=null;
 const allPass=bank.every(B=>B.some(([u,v])=>u===0n&&v===null));
 for(let v=0;v<bank.length;v++){
  const b=bank[v];b.sort((a,c)=>a[0]<c[0]?-1:a[0]>c[0]?1:0);
  let top=-1n;for(const [l,h] of b){if(l>top+1n)break;if(h===null){top=null;break;}if(h>top)top=h;}
  if(top===null)whole++;else{
   if(b.length)partial++;
   const x=r+D*(BigInt(v)+Q*(top+1n));
   if(least===null||x<least)least=x;
  }
  const x=r+D*BigInt(v),named=x%9n===8n||x%81n===40n;
  if(!allPass&&((top===null)!==named||((top!==null)&&b.length)))different++;
 }
 out.push([String(r),bits,whole,partial,different,least===null?null:String(least)]);
}
 function words(i,run,a,A,bits){
  if(i===N){test(a,bits);return;}
  const m=1n<<BigInt(i);
  for(const r of [a,m+a]){let y=r;for(const p of bits)y=(y*(p==="1"?3n:1n)+(p==="1"?1n:0n))/2n;
    const b=Number(y&1n),B=A*(b?3n:1n);
    if((!b||run<2)&&B>2n*m)words(i+1,b?run+1:0,r,B,bits+b);}
 }
 words(0,0,0n,1n,"");
 return out;
}
for(const R of [1,6,7,8,9,10,11]){
 const a=run(30,R), bad=a.filter(t=>t[5]!==null);
 const c=R<=6?0:R<=9?10*3**(R-4):112*3**(R-6);
 if(a.length!==59||bad.length!==44||bad.some(t=>t[2]!==c||t[3]!==0))
   throw Error("coverage census");
 if(String(bad.reduce((s,t)=>s===null||BigInt(t[5])<s?BigInt(t[5]):s,null))!=="31973371")
   throw Error("incorrect first unserved seed");
 if(R>=7&&R<=9&&bad.some(t=>t[4]!==0))throw Error("incorrect first residue set");
 console.log(R,59-bad.length,c);
}
```
To check the full mod-729 list, at R=10 collect x mod 729 from the complete leaf intervals of each non-universal class. Each of the 112 residues occurs exactly 81 times per cylinder; compare the difference with the listed 22. The tested intervals in all other leaves are empty. This is a finite-duration join theorem, not a claim that the same filters work at every depth or that a general seed descends.
