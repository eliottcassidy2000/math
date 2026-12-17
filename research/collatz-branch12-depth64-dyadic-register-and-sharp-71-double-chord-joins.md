# All 9,365 branch-12 depth-64 addresses lift to 5/13 double chords and fresh joins

Of the 74,130 depth-64 universally nondescending no-111 dyadic classes, exactly **9,365** are on forward branch 12. Every one of them occurs on the known 5/13 norm orbit, with simultaneous integer square chords, after shortening the marked stride. On **each** class, both of the [known length-71 shared ordinary-fresh-join cylinders](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md) lift to infinitely many positive seeds. The inverse pairs have lengths (71,65) and (71,70). Thus **71 is sharp even inside the depth-64 corridor**. Neither rival is asserted square.

The other live pair, 12/13, realizes **no** depth-64 class, even allowing any other integral norm orbit. Each of the two original integral rays with its full published marking stride realizes zero such classes. This is a case where preserving every coordinate of an auxiliary chart instead of just the required divisibilities artificially freezes usable seed digits.

## 1. Depth-64 dyadic census

The exact forward recursion appends a seed bit, updates the affine constant and odd-count multiplier, and stops at a third consecutive odd bit or whenever the leading slope falls below one. A positive affine carry cannot make a slope below one universally nondescending on a residue class. Conversely a slope strictly above one makes every positive lift nondescending. Equality cannot occur after any positive number of shortcuts. The census verifies the historical total 74,130, the branch-12 count 9,365 at x≡7163 mod 8192, and that **all 9,365** lie in x≡23547 mod 131072. (Thus the depth-64 subset is inside an even smaller coset of the available register.)

## 2. Use the right 5/13 stride

Use the [positive norm representative and initial exponent 203925](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md) with D=125995, X=27875a, Y=80b. The [published maximal marking step](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md) is L=15290200741155840000000. Shorten it to H=L/2048. Exact modular powering verifies that ε^H still preserves all odd marks (at 3^14, 5^7, 113, 223²), and that its imaginary part has 2-adic valuation six. The initial X is odd and Y has valuation four. Its scalar is 1 mod 8. Between two marked powers with index difference j, the imaginary part changes at valuation 6+v₂(j), by squaring and the odd-power binomial expansion. The scalar part minus one has valuation 11+2v₂(j) by norm one. Thus the term D·b_j·Y in the X difference dominates at valuation 10+v₂(j); Y keeps valuation four along the entire ray. Squaring X adds exactly one digit since X is unchanged mod 4. The seed formula adds five more:
```
v₂(x_m−x_l)=16+v₂(m−l).
```
In particular all required dyadic marks hold, and the ray visits every lift of x≡23547 mod 65536. The exact ternary gain remains fourteen: ε^H has imaginary valuation fourteen at 3, and X,Y are units there. By the [same-address ternary valuation proof](https://github.com/eliottcassidy2000/math/blob/4ef9aff4d40a20f854f57912223495b5f86aa96d/research/collatz-branch12-double-square-chords-exact-ternary-register.md), v=(x−x₀)/(8192·3^14) has the same ternary difference valuation as the index. CRT in the **index** now prescribes any of the depth-64 words and any finite ternary residue independently. This is a consequence of two exact isometries on a single integral family, not multiplication of local square probabilities.

For example fix the depth-64 seed address 3473561777924103163 mod 2^64. For v=693064755647 and 7208444259323 mod 3^28, respectively, the powers of ε on the original representative may be taken to be
```
12289181951805508799083428688864955107485203925
35882770534526922540496880812933592680605203925
```
These numbers are exponents, not the seeds. The replay checks both marks and both root divisibilities on each actual norm power. Periodic further exponents give arbitrarily large positive seeds. The cited length-71 replay verifies the two legal inverse words on the entire corresponding ternary cylinders using the same first thirteen forward bits; their smaller-source inequalities hold on sufficiently large lifts. The no-overlap result through 70 in the larger two-branch search still applies in this smaller corridor.

## 3. 12/13 is already impossible at the seventeenth seed bit

Here X²−23765110 Y²=−669167250. Modulo 8, an even Y would give X²≡6, impossible. For odd Y the norm gives X²≡4 mod 8, so v₂(X)=1 and X²≡4 mod 32. The root divisor 27875 is odd, so the first chord equation forces x≡89083 mod 131072, instead of 23547. This excludes the whole 12/13 graph edge at depth 64, not just the published witness. For reference, the two overly restricted original rays have raw dyadic gains 27 and 28 and neither intersects the census. Shortening the 5/13 stride changes the conclusion; no choice of stride can remove the low-bit norm obstruction on 12/13.

```js
function normOne(D,M){
 let A=0n;while((A+1n)*(A+1n)<=D)A++;
 let m=0n,d=1n,a=A,C=[];
 do{m=d*a-m;d=(D-m*m)/d;a=(A+m)/d;C.push(a)}while(a!==2n*A);
 const L=C.length,N=L*(L&1?2:1);
 let p=1n,r=0n,q=0n,s=1n;
 for(let k=0;k<N;k++){const u=k===0?A:C[(k-1)%L];[p,r]=[(u*p+r)%M,p];[q,s]=[(u*q+s)%M,q];}
 return {L,U:[p,q]};
}
function mul(D,[a,b],[c,d],M){return [(a*c+D*b*d)%M,(a*d+b*c)%M]}
function power(D,a,k,M){let b=[1n,0n];while(k){if(k&1n)b=mul(D,b,a,M);a=mul(D,a,a,M);k>>=1n;}return b}
function val(x,p){if(x===0n)return "≥cap";let k=0;while(x%p===0n){x/=p;k++;}return k;}



const C=[
[5n,113n,85n,125995n,80n,203925n,15290200741155840000000n,[18008697289626458961461397250n,50734763773610780517650785n]],
[12n,10657n,13349n,23765110n,5n,1068347n,90125923284567360000000n,[45991060386863781512450716977387766531572181309216776207189169907525956747788357664143593316656017140481071148038850n,9434165888624350955170217413382745570217630487843381141690389894308537629217100720263346519278448945597607631815n]]];
const M=1n<<64n, A0=27875n,S0=8192n*3n**14n,X0=1019n+512n*3n**14n*12n;
function inv(x,m){let z=1n;for(let k=1;k<=8;k++)z=z*(2n-x*z)%m;return z;}
function mod(x,m){return (x%m+m)%m;}
function nOf(X,i,a,b){return mod(((1n<<i)*X*X*inv(A0*A0,M)-b)*inv(a,M),M);}

function corridor(){
 const out=[];function dfs(j,n,y,a,run){
  if(j===64){out.push(n);return;}
  const H=1n<<BigInt(j);
  for(let b=0;b<2;b++){
   let z=y+BigInt(b)*a,odd=Number(z&1n);if(odd&&run===2)continue;
   let A=odd?3n*a:a;
   if(A<2n*H)continue;
   dfs(j+1,n+BigInt(b)*H,odd?(3n*z+1n)/2n:z/2n,A,odd?run+1:0);
  }
 }
 dfs(0,0n,0n,1n,0);return out;
}


const n64=corridor(),limit=1n<<64n,dyad=3473561777924103163n;
if(n64.length!==74130||n64.filter(n=>n%8192n===7163n).length!==9365||
   n64.some(n=>n%8192n===7163n&&n%131072n!==23547n)||!n64.includes(dyad))throw Error("depth64");
for(let [i,a,b,D,f,k,L,P] of C){
 const W=normOne(D,M).U,F=power(D,W,L,M),q=mul(D,P,power(D,W,k,M),M);
 let n=nOf(q[0],i,a,b),v=i===5n?27:28;
 if(v!==val(mod(nOf(mul(D,q,F,M)[0],i,a,b)-n,M),2n)||
    n64.some(x=>mod(x-n,1n<<BigInt(v))===0n))throw Error("original rays");
}
const [i,a,b,D,f,k,L,P]=C[0],H=L/2048n,V=normOne(D,M).U,
 q=mul(D,P,power(D,V,k,M),M),G=power(D,V,H,M);
if(H%32n||!(H%64n)||val(G[1],2n)!==6||G[0]%8n!==1n||val(q[1],2n)!==4||q[0]%2n!==1n||
  nOf(q[0],i,a,b)%65536n!==23547n)throw Error("short stride");
for(const [p,e] of [[3n,14],[5n,7],[113n,1],[223n,2]]){
 const J=p**BigInt(e),F=power(D,normOne(D,J).U,H,J);
 if(F.join()!=="1,0")throw Error("odd mark");
}
const J=3n**15n;
if(val(power(D,normOne(D,J).U,H,J)[1],3n)!==14)throw Error("ternary gain");
const next=C[1];if(mod(-669167250n,8n)!==6n||next[3]%8n!==6n||nOf(2n,12n,next[1],next[2])%131072n!==89083n)throw Error("global pair12 mark");
const known=[
 [693064755647n,12289181951805508799083428688864955107485203925n],
 [7208444259323n,35882770534526922540496880812933592680605203925n]];
for(const [r,k] of known){
 const x0=X0+S0*r,U=S0*3n**28n;
 const T=limit*3n**42n, Z=A0*A0*f*a*T;
 const unit=normOne(D,Z).U,[X,Y]=mul(D,P,power(D,unit,k,Z),Z);
 if(X%A0||Y%f)throw Error("root divisibility");
 const num=(1n<<i)*(X/A0)**2n-b;
 if(num%a||mod(num/a-dyad,limit)||mod(num/a-x0,3n**42n))throw Error("same seed check");
}
console.log(n64.length,9365,known.map(a=>a.map(String)));
```
