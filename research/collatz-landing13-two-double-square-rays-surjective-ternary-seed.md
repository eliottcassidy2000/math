# Both landing-13 double-square Pell rays reach every ternary seed phase

The [two genuine integer double-square chord pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/283a3bff00966899814991b87300f22fbb654689/research/collatz-first-thirteen-global-double-square-chord-pair-classification.md), (5,13) and (12,13), each admit an infinite marked Pell ray. On **each of those rays**, every ternary residue class of the branch-12 parameter v occurs infinitely often, where the seed is `x=1019+512·3^14·12+8192·3^14 v`. This is an exact integral parametrization statement. It removes the need to solve a new marked Pell problem whenever a shared **ordinary** fresh-join cylinder is found for either pair. The smaller source still need not be square, and this note does not assert that a simultaneous join cylinder has already been found.

The earlier witness uses X²−DY²=N, X=A times the first chord root, and checks a modulus K=a S A² s with S=8192·3^14, A=27875. Rather than choose an arbitrary period, use the exact unit order L modulo K. The table gives the nontrivial modular precision:

| Pair | D | L modulo K (order) | F=ε^L, second coordinate divided by 3^14 mod 3 |
|---|---:|---:|---:|
| 5,13 | 125995 | 15290200741155840000000 | 2 |
| 12,13 | 23765110 | 90125923284567360000000 | 1 |

Both F are the identity mod K, so they preserve the exact integer progression and the two chord divisibilities. At 3, the first coordinate is 1 and the second has valuation exactly 14. Also X and Y are 3-units on each marked ray: the first square chord is a fixed nonzero residue mod 3 on the seed progression and the norm modulo 3 gives X²=DY².

For two indices j and i, the second coordinate of F^(j−i) has valuation 14+v₃(j−i). This follows by cubing and by taking powers prime to 3; the linear term in the second coordinate is a unit times 3b when cubing and the term D b³ has higher valuation. The real coordinate differs from 1 with twice that valuation by the norm. Hence X_j−X_i has valuation 14+v₃(j−i), since Y_i is a unit. The same holds for the difference of the squared coordinates since X_j+X_i is a unit. The seed relation scales this difference by m/(a A²), a 3-unit, then the parameter v divides by S. Thus **v₃(v_j−v_i)=v₃(j−i)**. In particular the marked rays are bijective through each full power-of-3 cycle.

Any *finer dyadic* seed cylinder already known to contain one point of the ray can be held while prescribing the ternary phase. Refine the power of 2 in K enough to determine that cylinder and replace F by a suitable 2-power of F. The kernel of reduction between these 2-power quadratic algebras is a 2-group, and such a stride still has precisely the same 3-adic valuation. This does not show that an arbitrary finer dyadic word occurs on a particular ray. It does show that a branch-12 ordinary two-landing hit cylinder, once verified, meets each corresponding marked Pell ray in infinitely many actual integer seeds, including any compatible prescribed dyadic word. A conjugate norm ray or a finite local solution is not substituted for the published positive ray.

Archive connections: [the joint-square conic card](https://github.com/eliottcassidy2000/abstract-structures/blob/ad3f0c55ae9628cbc030bdc17924158ca929024a/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md) separates a shared join phase from a shared chord; the [marked 5-adic rival clock](https://github.com/eliottcassidy2000/math/blob/1903b7db84773bded80d456b8b098b7a105e1c10/research/collatz-twenty-odd-five-adic-square-root-and-cooling-exact-independence.md) supplies the valuation-isometry proof; [Pell reflection and phase banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) motivate computing the exact period, since overmultiplying it by 3 would artificially freeze a digit.

```js
const A=[{"i":5,"a":"113","m":"32","A":"27875","C":"28928","s":"80","D":"125995","N":"-2281206375","K":"275223613340805120000000","pri":[["2",17],["3",14],["5",7],["113",1],["223",2]],"ord":["65536","531441","156250","113","99458"],"period":"15290200741155840000000","u3":["3447035839","451953666"],"stride":["1","1473154452"]},{"i":12,"a":"10657","m":"4096","A":"27875","C":"21314","s":"5","D":"23765110","N":"-669167250","K":"1622266619122212480000000","pri":[["2",13],["3",14],["5",7],["223",2],["10657",1]],"ord":["4096","1062882","156250","99458","10657"],"period":"90125923284567360000000","u3":["2208353462","1676204667"],"stride":["1","3333729393"]}];
function unit(D){const r=BigInt(Math.floor(Math.sqrt(Number(D))));let b=r,m=0n,q=1n,X=0n,x=1n,Y=1n,y=0n;
for(;;){[X,x]=[x,b*x+X];[Y,y]=[y,b*y+Y];if(x*x-D*y*y===1n)return [x,y];m=q*b-m;q=(D-m*m)/q;b=(r+m)/q;}}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const Q of A){
 const {D,N,K}=Object.fromEntries(['D','N','K'].map(k=>[k,BigInt(Q[k])])),e=unit(D);
 const mul=([x,y],[u,v],p)=>[(x*u+D*y*v)%p,(x*v+y*u)%p];
 const pow=(k,p)=>{let a=[1n,0n],b=e;for(;k;k>>=1n){if(k&1n)a=mul(a,b,p);b=mul(b,b,p);}return a;};
 let L=1n,M=1n;
 Q.pri.forEach(([p0,s],i)=>{const p=BigInt(p0),m=p**BigInt(s),o=BigInt(Q.ord[i]);M*=m;
 if(pow(o,m).join()!=='1,0')throw Error('period');
 let z=Number(o);for(let q=2;q<=z;q++)if(z%q===0){while(z%q===0)z/=q;if(pow(o/BigInt(q),m).join()==='1,0')throw Error('exact local period');}
 L=L*o/gcd(L,o);});
 if(M!==K||String(L)!==Q.period||N%3n!==0n||D%3n!==1n)throw Error('marks');
 const w=pow(L,3n**20n);
 if(w.map(String).join()!==Q.stride.join()||w[1]%(3n**14n)!==0n||w[1]%(3n**15n)===0n)throw Error('valuation');
}
```
