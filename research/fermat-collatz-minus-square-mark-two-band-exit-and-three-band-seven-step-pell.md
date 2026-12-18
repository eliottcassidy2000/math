# Minus Collatz marked square pairs: an absolute two-band exit, a three-band local-global veto, and sharp seven-step repair

December 18, 2026. This follows [Weil's first five-step square repair](https://github.com/eliottcassidy2000/math/blob/3e46d75213db4aeeaaef434af37d8d540e416c23/research/weil-collatz-two-band-square-repair-exact-five-step-delay.md), [the deeper three-band seam](https://github.com/eliottcassidy2000/math/blob/f9e0afdaefa813db8e50860b2079e12c6294efe1/research/erdos-collatz-deep-fixed-minus-seam-four-step-square-repair.md), and [the exact 144/1440 shared-step square test](https://github.com/eliottcassidy2000/abstract-structures/blob/c6cfab2eae7f55d84ca74db5e06ae92ddd9aa6d2/abstract-concepts/collatz-144-1440-shortest-join-one-shared-step-square-exit.md). In the accelerated positive-magnitude minus rail T_-(x)=(3x−1)/2^a on positive odd inputs, assume M>=2 and the first square-marked source has an odd predecessor (in particular it is not divisible by 3). This is a local exact result on the minus rail; no positive +1 Collatz period or convergence is asserted.

## 1. A square mark forces departure from two bands, at three or five edges

For all edges staying in [M,8M), the possible a are 1,2,3,4. The square condition is (2^a+3)x−1=2^a z². At a=1,2,4 it forces z² respectively 2 mod 5, 5 mod 7, or 13 mod 19, all impossible. Thus a=3 is the only square-mark type in either a two- or three-band window.

Write its square root as z=2v, so

    x=(32v²+1)/11,   y=T_-(x)=(12v²−1)/11.

A source having an odd predecessor is nonzero mod 3, and the mark forces x=2 mod 3, hence v is a multiple of 3. The two dyadic lanes are exact.

- If v is even, x=35 mod 128, hence y=13 mod 16. The next edge has exponent 1, the subsequent source is 3 mod 8, and its next exponent is at least 3. If x,y belong to [M,4M), that first continuation remains in the window (it is <(9/4)M); the next is <(27/32)M. Thus the third odd edge counting the marked one exits down. This is attained at x=419 ->157 (sum 24²), then 235 ->11 in the window M=157.
- If v is odd, x=3+256k for integer k>=1. Then y=1+96k, and the next four exponent-one edges land at 1+144k, 1+216k, 1+324k, 1+486k. The first two continuation sites always stay in the two bands; the third may exit upward, the fourth always does, since (1+486k)/(1+96k)>4. The longest internal continuation is three odd steps, attained at x=1283 ->481 (sum 42²), followed by 721,1081,1621,2431, choosing M=481. This is exactly the previously named 1440 minus-rail square-exit source.

No intervening exponent-one edge is a square mark. The downward edge in the even lane already leaves the window. Therefore a trajectory confined to two bands cannot contain a square mark and continue indefinitely, let alone contain two square marks. This is a literal 3-to-5 edge horizon on the two root-parity lanes, rather than an identification with Moore degrees.

Any two such square marks inside a common finite height window must have max/min>128/27: the even lane's third edge from x has height strictly below 27x/128, and the odd lane must include the fourth exponent-one continuation, whose ratio to y is 81/16−65/(16y). With a predecessor, odd v is a multiple of 3 and is ±1 mod 11, so v>=21, y>=481 and this ratio exceeds 128/27. For windows wider than 8 the bound is automatic; for narrower windows the only marked exponent is 3.

## 2. Sharp three-band separation is seven odd steps

For the next marked source, its incoming exponent must be even (2 or 4): T_-(u)=−2^(−a) mod 3, and a square source with predecessor is 2 mod 3. The initial exponent is 3. A one-step separation is thus impossible. Enumerate words of l=2,...,7 exponents between the two named sources; append the second marked exponent 3, and require all odd labels within [M,8M) for some integer M>=2. The latter condition is exactly every label >=2 and all ordered pair inequalities x_i<8x_j; choose M=min x_i.

Each affine label is (P x−C)/D, where P=3^i, D=2^(sum exponents), and an exponent e updates (P,C,D) to (3P,3C+D,2^e D). The pair inequalities are integer linear interval tests. The exact parity guard determines one class x=R mod 2^H. The initial square, with v=3u, gives x=(288u²+1)/11, hence

    9u² = (11R−1)/32 mod 11*2^(H−5)

when the right side is integral. The following finite replay uses the physical interval and the dyadic square condition, then the integer norm condition below. No candidate with l<=5 survives; the only candidates at l=6 and 7 are 311112 and 3111112 respectively.

For an l-step word with total halving count A, write the second marked source x'=(3^l x−C)/2^A and its root as 6u'. Then

    2^A u'^2 − 3^l u² = (3^l−11C−2^A)/288.

Multiplying by two if A is odd and absorbing square factors yields

    X²−D Y²=N,
    D=2^(A mod 2)*3^(l mod 2), X=2^ceil(A/2) u', Y=3^floor(l/2) u.

| l | word before second mark | R mod 2^H | D,N | pins |
|---:|---|---|---|---|
|6|311112|3331 mod 8192|2,−146|32 divides X; 27 divides Y; 9(Y/27)²=1145 mod 2816|
|7|3111112|7683 mod 16384|3,−227|32 divides X; 27 divides Y; 9(Y/27)²=2641 mod 5632|

### The six-step local-global veto

The norm −146 in Q(sqrt2) has exactly two positive normalized representatives (4,9) and (24,19) under multiplication by 3+2sqrt2. Normalize X+Ysqrt2 to [sqrt146,(3+2sqrt2)sqrt146); then Y<26, X<35. The congruence period mod 76032=27*2816 is 576 for each representative, and **neither orbit contains a phase satisfying all three pins**. This proves a global integer exclusion, not just a bounded search.

Yet the pinned norm passes every local modulus. At 2 take X=0, Y=sqrt73 in Z_2 (73=1 mod 8). Then 9(Y/27)^2=73/81=1145 mod 256. At 3 take Y=0, X=sqrt(−146) in Z_3 since −146=1 mod 3. At 11 take Y=108, giving u=4 and X²=23182=5 mod 11, which has a simple square root. At every other prime take (4,9). The pins only involve 2,3,11; Chinese remaindering gives solutions modulo every finite modulus to the same pinned norm data (interpret the divided congruence after multiplying by its fixed denominators). This is an explicit small discriminant model of the difference between the current 110-halving local checks and actual integral unit orbits. It is not a claim about that larger norm.

### The seven-step case is attained, with complete marked phases

The norm −227 in Q(sqrt3) has precisely normalized seeds (4,9),(19,14) under the unit 2+sqrt3. Normalize as above, giving Y<18, X<29. Mod 152064=27*5632 both orbits have period 34560 and exactly 32 allowed phases; first phases are 342 and 89. The physical interval has no upper cutoff. All 64 residue-phase families continue infinitely and give the same word. The least source is the seed (19,14) multiplied by (2+sqrt3)^89, and has 103 decimal digits:

    X=17309116700237077600280956230928249026496593637020896
    Y=9993423186316523603556615036075987584393918293846959
    x=3586747725461142957880963761059644148872761144336400612408406706645115840344489681976795910635575795203

Choosing M=y=T_-(x) yields a three-band path with word 31111123 and both marked square sums. For this word the maximum is the fifth exponent-one continuation after y, and the minimum is y. Its exact ratio is (243y−211)/(32y), strictly below 243/32=7.59375. It increases in y, so the earliest phase above gives the least width for this shortest word. The threshold is strict for an open upper endpoint; arbitrary longer words may need less width.

**1440 echo with an actual carrier:** every one of the 64 valid phase families has x=1283 mod 1440, hence x=131 mod 144, exactly the small 1440 minus-rail marked source in the previous shared-step repair. Extending the residue clock by factor 5 leaves the period unchanged and every allowed phase gives this value. The small source 1283 itself does not follow the full two-mark word (it takes exponent 2 after four ones). Thus the successful integer phase is visible in 1440, but that read does not certify the next mark.

## 3. Reproducible finite exhaustion and full local-orbit test

The following integer code uses an overapproximating local dyadic screen, which is sufficient for the exclusions because only the named two candidates remain. A square modulo 2^T has even valuation below T and odd part 1 modulo 2^min(3,T−valuation). Dividing by 36 is valid because both roots are multiples of six. The subsequent Pell replay uses exact representatives and every phase. The bound Y<=40, X<=100 is larger than both normalized ranges.

```js
function gen(l){
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const out=[],stats={total:0,phys:0,mod32:0,dyadic:0,norm:0};
function check(w){
 stats.total++;
 let p=1n,c=0n,d=1n,R=1n,L=2n,arr=[[p,c,d]];
 for(let a of [...w,3]){
  let r=null,Q=1n<<BigInt(a);
  for(let i=0n;i<Q;i++){let u=(p*(R+L*i)-c)/d;if((3n*u-1n)%(2n*Q)===Q){r=R+L*i;break}}
  if(r===null)throw Error("lift");R=r;L*=Q;c=3n*c+d;p*=3n;d*=Q;arr.push([p,c,d]);
 }
 let lo=2n,hi=null;
 for(let [p,c,d] of arr){lo=lo>ceil(2n*d+c,p)?lo:ceil(2n*d+c,p);
 for(let [q,e,f] of arr){let a=p*f-8n*q*d,b=c*f-8n*e*d;
  if(a>0n){let t=floor(b-1n,a);hi=hi===null||t<hi?t:hi;}
  else if(a<0n){let t=ceil(1n-b,-a);if(t>lo)lo=t;}
  else if(b<=0n)return;
 }}
 if(hi!==null&&hi<lo)return;stats.phys++;
 if((11n*R-1n)%32n)return;stats.mod32++;
 let H=L.toString(2).length-1,T=H-5,modY=1n<<BigInt(T),rhs=(11n*R-1n)/32n;
 const rem=(x,m)=>(x%m+m)%m;
 let v=rem(rhs,modY),k=0;if(v){while(v%2n===0n){v/=2n;k++}if(k%2||v%(1n<<BigInt(Math.min(T-k,3)))!==1n)return;}
 stats.dyadic++;
 let [P,C,D]=arr.at(-2),A=D.toString(2).length-1, K=(P-11n*C-D)/8n,par=A%2,n=K*(1n<<BigInt(par));if(n%36n)return;stats.norm++;
 out.push({w:w.join(""),R:String(R),L:String(L),H,T,rhs:String(rhs),lo:String(lo),hi:hi===null?null:String(hi),N:String(n/36n),D:(par?2:1)*(l%2?3:1),Xpin:String(1n<<BigInt(Math.ceil(A/2))),Ypin:String(3n**BigInt(Math.floor(l/2)))});
}
function go(w){if(w.length===l-1){check([...w,2]);check([...w,4]);return}for(let a=1;a<=4;a++)go([...w,a]);}
go([3]);return {stats,out};
}
for(let l=2;l<=5;l++)if(gen(l).out.length)throw Error("early");
if(gen(6).out.map(x=>x.w).join()!=="311112"||gen(7).out.map(x=>x.w).join()!=="3111112")throw Error("word census");
function pos(a,b,D){if(a>=0n&&b>=0n)return a>0n||b>0n;if(a<=0n&&b<=0n)return false;return a>0n?a*a>BigInt(D)*b*b:BigInt(D)*b*b>a*a}
function reps(D,N,A,B){D=BigInt(D);N=BigInt(N);A=BigInt(A);B=BigInt(B);let r=[];for(let y=0n;y<=40n;y++)for(let x=0n;x<=100n;x++)if(x*x-D*y*y===N&&pos((-N)*(A*A+D*B*B)-(x*x+D*y*y),(-N)*2n*A*B-2n*x*y,D))r.push([Number(x),Number(y)]);return r;}
function orbit(d,N,A,B,M,XP,YP,rhs,T){
 const out=[];for(let [x,y] of reps(d,N,A,B)){let a=x,b=y,n=0,hits=[];do{if(a%XP===0&&b%YP===0){let u=b/YP;if((9*u*u-rhs)%(11*2**T)===0)hits.push(n)}[a,b]=[(A*a+d*B*b)%M,(B*a+A*b)%M];n++;if(n>1e7)throw Error("period")}while(a!==x||b!==y);out.push({x,y,n,hits});}return out;
}
const a=orbit(2,-146,3,2,76032,32,27,1145,8),b=orbit(3,-227,2,1,152064,32,27,2641,9);
if(a.length!==2||a.some(x=>x.n!==576||x.hits.length))throw Error("six");
if(b.length!==2||b.some(x=>x.n!==34560||x.hits.length!==32)||b[0].hits[0]!==342||b[1].hits[0]!==89)throw Error("seven");
let X=19n,Y=14n;for(let i=0;i<89;i++)[X,Y]=[2n*X+3n*Y,X+2n*Y];
const u=Y/27n,v=X/32n,x=(288n*u*u+1n)/11n;
let path=[x];for(let e of [3,1,1,1,1,1,2,3]){
 let z=3n*path.at(-1)-1n;if(z%(1n<<BigInt(e))||z%(1n<<BigInt(e+1))===0n)throw Error("word");
 path.push(z/(1n<<BigInt(e)));
}
let lo=path.reduce((a,b)=>a<b?a:b),hi=path.reduce((a,b)=>a>b?a:b);
if(hi>=8n*lo||path[0]+path[1]!==(6n*u)**2n||path[7]+path[8]!==(6n*v)**2n||x%1440n!==1283n)throw Error("witness");
for(let [x,y] of [[4,9],[19,14]]) {
 let a=x,b=y,n=0,h=0,M=152064*5;
 do{if(a%32===0&&b%27===0){
 let u=b/27;if((9*u*u-2641)%5632===0){h++;if((288*(u%5)**2+1)*131%1440!==1283)throw Error("1440")}
 }[a,b]=[(2*a+3*b)%M,(a+2*b)%M];n++;
 }while(a!==x||b!==y);
 if(n!==34560||h!==32)throw Error("extended clock");
}
```

## 4. Fresh archive connections

- [The 146 noble polyhedra audit](https://github.com/eliottcassidy2000/math/commit/2e61122b6fbefe2cc75fcb098a217a3bb17c5760): four fissary parents, not two of the 146; D-4 alone has genus 21. The marked field locations share an integral norm relation with discriminant −475. This is independent of norm −146 here; the transferable lesson is that preserving both face and coordinate marks changes a classification.
- [Ribbon tournament automaton audit](https://github.com/eliottcassidy2000/math/commit/ecb0940278f51e234f58c637f5b8d599b38a7a81): the nonconstant five-letter residuals take at least 227 values in the finite census, but the proof of the identity-plus-nilpotent veto needed the actual block characteristic polynomial rather than rank. Here every local congruence passes for norm −146 yet the common integral orbit fails; a particularly small example of keeping the full object.
- [The archived 3–5–15 Moore split](https://github.com/eliottcassidy2000/math/commit/c7deb62c1db4b68bd3d16a2d3552d5103dc0429a) is literally five omitted-label matchings of three Petersen edges each; three colors give a root star and six-cycle and two complementary colors attach them. The 3/5 edge exit times above arise from the parity of the half-square root and are not graph degrees. They make a concrete alternate two-lane 3-to-5 threshold.
- [July Rosetta triangle](https://github.com/eliottcassidy2000/math/commit/7478ed6bc06eaf456a61dbb296bfdeb636867aa8) has conflicting unfilled row-8 predictions 225,226,227,218 and earlier exact harmonic/figurate matches. The prediction 227 is not an established numeric entry; the first genuine −227 norm here is independent.

The next test could minimize the shared window width over longer pairs, or add the fixed incoming seam to the 64 seven-step Pell phases. The local-global distinction in the six-step case is a small, fully solved arithmetic model for the much larger 110-halving norm. It does not imply that norm lies in the same class group or is insoluble.
