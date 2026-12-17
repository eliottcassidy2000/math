# Actual consecutive primes attain the minimum first-drop span 106

Let **N = 392956928868403897**. The prime offsets in the entire closed interval [N,N+106] are **exactly**
```
0, 4, 12, 22, 40, 46, 54, 60, 64, 72, 90, 100, 106.
```
Take the first six primes and the last six, retaining the intermediate prime N+54. Their half-gap words are (2,4,5,9,3) and (2,4,9,5,3). They agree in the first two and last entries, the half-span, every top entry modulo 4, and every valuation in the full absolute-difference triangle. Their left edges are (2,2,1,2,1) and (2,2,3,2,1). The first drops occur at depths 2 and 3, respectively, to positive values.

Thus **106 is the globally smallest physical span at one and at two preserved bits** in the marked odd-prime first-drop problem. This is about interior windows, not the leading-one Gilbreath conjecture. It does not claim the smallest starting prime among all span-106 witnesses.

## Lower bound, including the small-prime exception

The [all-separation admissible minimum](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) is 106 at both precisions. An actual earlier start >13 implies that the at-most-twelve marked sites alone are locally admissible: for p≤12 they avoid the residue −N because all their primes exceed 13, and larger p cannot be exhausted by twelve sites. It is legitimate to discard unmarked bridge sites for this span lower bound. For odd starts ≤13 the six-prime windows starting at 3, 5, 7, 11, 13 have no positive first drop at depth ≥2. The replay checks this separately. Therefore actual prime exceptions at small wheel primes cannot evade the lower bound.

## How the witness was found

The [minimal-cover height scan](https://github.com/eliottcassidy2000/math/blob/d8049ff7f91b52d9124a0a12ce21170e70b99146/research/littlewood-gilbreath-span106-preblocked-phases-no-prime-tuple-1e18.md) tested the first wheel cutoff for each of the six shortest tapes. Retaining *new* phases at the next prime produced 1,642, 3,100, 5,206, 263, 2,173 and 172 new residue classes, in that order. Checking those progressions through endpoint 10^18 left just one base-two strong probable-prime tuple after the prime sieve through 997. The witness is from the sixth tape: 37 is needed only at physical offset 70, and the primes up through 31 cover all other holes. The independently checkable certificate below proves all thirteen primes, rather than relying on probable primality or on the search. It also tests all 94 off-tape integers for explicit proper divisors.

## Exact certificate and replay

Each certified number x>2 has a base a and the complete recursively certified prime factor list of x−1, with repetitions. Check a^(x−1)=1 modulo x and gcd(a^((x−1)/q)−1,x)=1 for each prime divisor q of x−1. For any prime divisor l of x, these tests force the order of a modulo l to be x−1, hence l≥x. The only base case is 2. No probable-prime step is used by the verifier.

```js
const cert={"2":[0,[]],"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"61":["2",["2","2","3","5"]],"71":["7",["2","7","5"]],"73":["5",["2","2","2","3","3"]],"89":["3",["2","2","2","11"]],"101":["2",["2","2","5","5"]],"113":["3",["2","2","2","2","7"]],"139":["2",["2","3","23"]],"149":["2",["2","2","37"]],"163":["2",["2","3","3","3","3"]],"179":["2",["2","89"]],"193":["5",["2","2","2","2","2","2","3"]],"199":["3",["2","3","3","11"]],"223":["3",["2","3","37"]],"227":["2",["2","113"]],"239":["7",["2","7","17"]],"251":["6",["2","5","5","5"]],"271":["6",["2","3","3","3","5"]],"349":["2",["2","2","3","29"]],"359":["7",["2","179"]],"379":["2",["2","3","3","3","7"]],"397":["5",["2","2","3","3","11"]],"443":["2",["2","13","17"]],"449":["3",["2","2","2","2","2","2","7"]],"479":["13",["2","239"]],"487":["3",["2","3","3","3","3","3"]],"593":["3",["2","2","2","2","37"]],"673":["5",["2","2","2","2","2","3","7"]],"739":["3",["2","3","3","41"]],"797":["2",["2","2","199"]],"1069":["6",["2","2","3","89"]],"2029":["2",["2","2","3","13","13"]],"2087":["5",["2","7","149"]],"2503":["3",["2","3","3","139"]],"2693":["2",["2","2","673"]],"2789":["2",["2","2","17","41"]],"3491":["2",["2","5","349"]],"3593":["3",["2","2","2","449"]],"5077":["2",["2","2","3","3","3","47"]],"5237":["3",["2","2","7","11","17"]],"7793":["3",["2","2","2","2","487"]],"9293":["2",["2","2","23","101"]],"10627":["5",["2","3","7","11","23"]],"12323":["2",["2","101","61"]],"20431":["3",["2","3","3","5","227"]],"20899":["2",["2","3","3","3","3","3","43"]],"21673":["10",["2","2","2","3","3","7","43"]],"23827":["2",["2","3","11","19","19"]],"25657":["5",["2","2","2","3","1069"]],"28351":["6",["2","3","3","3","3","7","5","5"]],"39887":["7",["2","7","7","11","37"]],"41893":["2",["2","2","3","3491"]],"41897":["3",["2","2","2","5237"]],"42083":["2",["2","53","397"]],"153871":["6",["2","3","5","23","223"]],"215191":["3",["2","3","3","3","5","797"]],"283511":["13",["2","5","28351"]],"376183":["5",["2","3","3","20899"]],"717967":["3",["2","3","3","39887"]],"854957":["2",["2","2","23","9293"]],"980689":["7",["2","2","2","2","3","20431"]],"1917079":["6",["2","3","41","7793"]],"2266447":["3",["2","3","7","7","13","593"]],"2366017":["5",["2","2","2","2","2","2","3","12323"]],"2764939":["2",["2","3","11","41893"]],"10773419":["2",["2","19","283511"]],"11768269":["2",["2","2","3","980689"]],"102012233":["3",["2","2","2","7","71","25657"]],"140771329":["7",["2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","3","179"]],"283727693":["2",["2","2","37","1917079"]],"344008241":["3",["2","2","2","2","31","5","37","23","163"]],"563085317":["2",["2","2","140771329"]],"2064049447":["5",["2","3","344008241"]],"2706569377":["5",["2","2","2","2","2","3","7","379","10627"]],"189704496281":["3",["2","2","2","31","5","13","11768269"]],"392956928868403897":["5",["2","2","2","3","17","5077","189704496281"]],"392956928868403901":["3",["2","2","7","11","31","5","5","13","73","2029","854957"]],"392956928868403909":["2",["2","2","3","3","3","3","3","717967","563085317"]],"456521100869":["2",["2","2","7","23","17","271","153871"]],"196478464434201959":["7",["2","215191","456521100869"]],"392956928868403919":["13",["2","196478464434201959"]],"12279904027137623":["5",["2","23","41897","2693","2366017"]],"392956928868403937":["3",["2","2","2","2","2","12279904027137623"]],"1002441145072459":["2",["2","3","7","23","13","443","479","376183"]],"28068352062028853":["2",["2","2","7","1002441145072459"]],"392956928868403943":["5",["2","7","28068352062028853"]],"392956928868403951":["6",["2","3","5","5","23","42083","2706569377"]],"392956928868403957":["2",["2","2","3","7","2266447","2064049447"]],"392956928868403961":["3",["2","2","2","5","19","2789","21673","359","23827"]],"142405418257":["5",["2","2","2","2","3","37","29","2764939"]],"392956928868403969":["14",["2","2","2","2","2","2","2","2","3","3593","142405418257"]],"65492821478067331":["3",["2","3","5","47","89","193","251","10773419"]],"392956928868403987":["3",["2","3","65492821478067331"]],"104177340633193":["5",["2","2","2","3","17","2503","102012233"]],"392956928868403997":["2",["2","2","23","41","104177340633193"]],"392956928868404003":["2",["2","739","449","2087","283727693"]]};
const N=392956928868403897n,V=[0,4,12,22,40,46,54,60,64,72,90,100,106];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function pow(a,b,n){let v=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)v=v*a%n;return v;}
const ok=new Set([2n]);function prove(n){if(ok.has(n))return;
 const [s,F]=cert[String(n)],a=BigInt(s),Q=F.map(BigInt);
 if(Q.some(q=>q<2n||q>=n)||Q.reduce((x,y)=>x*y,1n)!==n-1n||pow(a,n-1n,n)!==1n)throw Error("factor or Fermat");
 for(const q of Q){prove(q);if(gcd(pow(a,(n-1n)/q,n)-1n,n)!==1n)throw Error("order");}
 ok.add(n);
}
for(const z of V)prove(N+BigInt(z));
const P=[2,3,5,7,11,13,17,19,23,29,31,37];
function guard(z){return P.find(p=>(N+BigInt(z))%BigInt(p)===0n);}
const only37=[];
for(let z=0;z<=106;z++)if(!V.includes(z)){const p=guard(z);if(!p||BigInt(p)>=N+BigInt(z))throw Error("off-tape");if(p===37)only37.push(z);}
if(String(only37)!=="70")throw Error("37 guard");
function tri(x){const A=[x];while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));A.push(x);}return A;}
const A=tri(V.slice(1,6).map((x,i)=>(x-V[i])/2)),B=tri(V.slice(8).map((x,i)=>(x-V[i+7])/2));
const v=x=>x===0?99:31-Math.clz32(x&-x);
const d=T=>T.findIndex((r,i)=>i&&r[0]<T[i-1][0]);
if(A.flat().map(v).join()!==B.flat().map(v).join()||d(A)!==2||d(B)!==3||A[2][0]<=0||B[3][0]<=0||A[0].some((a,i)=>(a-B[0][i])%4))throw Error("marked fold");
if([0,1,4].some(i=>A[0][i]!==B[0][i])||A[0].reduce((u,x)=>u+x)!==B[0].reduce((u,x)=>u+x))throw Error("endpoints or width");
const small=[3,5,7,11,13,17,19,23,29,31];
for(let i=0;i<5;i++){const T=tri(small.slice(i+1,i+6).map((x,j)=>(x-small[i+j])/2));const j=d(T);if(j>=2&&T[j][0])throw Error("small start");}
```
