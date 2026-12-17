# The exact double-square compatibility graph on the first thirteen Collatz landings

The [length-65 overlap census](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md) found its two common ternary phases only between steps 5 and 12. [Nemenyi's independent obstruction](https://github.com/eliottcassidy2000/math/blob/1df3f1ee0f057014879f198803c008a23ae0598c/research/collatz-65-first-shared-square-chords-integral-pell-obstruction.md) already rules out integer square chords simultaneously at those landings. Here is the full compatibility graph, independent of the reverse budget.

On the marked branch \(x=1019+512\cdot3^{14}(12+16v)\), the only pairs of retained landings that can both have integer square chords are **(5,13) and (12,13)**. Both occur for arbitrarily large positive seeds in the marked progression, by the compact certificates below. On the corresponding branch with \(12\) replaced by \(14\), **no retained pair** can have simultaneous integer square chords. This is a graph of attainable chord labels, not of witnessed smaller fresh joins. In particular there is no triple square chord on either branch, and through reverse length 65 the genuine square-marked join sets at distinct landings are disjoint.

## Norm classification

Write a chord at time \(j\) as \(A_jx+C_j\) divided by \(2^j\), and assume both selected chords are squares. Eliminating \(x\) and removing the coefficient gcd gives \(u a^2-v b^2=w\). Take \(K\) so that \(D=uv/K^2\) is squarefree, set \(X=u a,\ Y=K b,\ N=-u w>0\). The enlarged equation \(X^2-DY^2=-N\) has the following outcomes:

| Landings | \(u,v,w\) | Integral seed on the indicated branch |
|---|---|---|
| 5,10 (both) | 3211,3616,−4773 | no primitive root class for any square divisor |
| 5,12 | 10657,14464,−18831 | four root classes; the smallest absolute denominators are 2,9,9,2 |
| 5,13 | 27875,28928,−81837 | yes |
| 10,12 | 10657,12844,−2655 | no primitive root class for any square divisor |
| 10,13 | 27875,25688,−35877 | no negative-norm representatives |
| 12,13 | 27875,21314,−24006 | yes |
| 5,8 | 985,904,−1215 | denominator magnitude 1 occurs, but only with the wrong norm sign |
| 8,10 | 3211,3940,−885 | enlarged norm soluble, but both integer orbits force the wrong seed bit |

For the exhaustive negative tests, divide \(X,Y\) by their gcd \(d\), necessarily with \(d^2\mid N\), and put \(n=N/d^2\). The primitive \(Y/d\) is a unit mod \(n\), so \(z=(X/d)(Y/d)^{-1}\bmod n\) is a square root of \(D\). For positive coordinates, writing \(X/d=nh+z(Y/d)\) gives an approximation of \((\sqrt D-z)/n\) within \(1/(2(Y/d)^2)\). Legendre's criterion makes it a convergent. In the [complete-quotient recurrence](https://doi.org/10.4153/CMB-2011-118-9), with \(P_0=-z,Q_0=n\), the associated norm at convergent \(i\) equals \((-1)^{i+1}nQ_{i+1}\). Indeed \(E_i=(\sqrt D-z)k_i-nh_i\) satisfies \(E_{i-1}=-\alpha_{i+1}E_i\), and taking norms with \(E_{-1}=-n\) gives the identity by telescoping. Repeat the state \((P_i,Q_i,i\bmod2)\) to certify the full sign-aware period without a bound on \(X,Y\).

One representative per root class suffices: the ratio of two primitive points of the same norm and root class is an element of \(\mathbb Z[\sqrt D]\) of norm \(1\), as follows by multiplying by the conjugate and reducing each numerator modulo \(n\). The norm-one units are generated up to sign by the positive fundamental unit. The sign-period recurrence enumerates all root classes having a representative.

## The frozen bit at 8 and 10

The two representatives, after restoring \(d=13\), are \((28405,208)\) and \((2461355,17992)\) for \(D=18715\). The fundamental unit is \(49249+360\sqrt{18715}\). Multiplication by it or its inverse preserves \(Y=0\bmod8\) and \(X\bmod32\); both representatives give \(a=X/3211=\pm1\bmod32\) when \(a\) is integral. Then \(985x+1085=256a^2\) forces \(x=4091\bmod8192\), while the prescribed branch forces \(x=8187\bmod8192\). These coincide mod 4096. This is a square-chord obstruction on the full integral orbit, not an obstruction to the pair over the 2-adic integers.

## Positive certificates

For the pair (5,13), use the replay's displayed norm representative and the 203925th power of the positive fundamental unit. For (12,13), use the other displayed representative and the 1068347th power. These are compact integer certificates: replay checks the norm and the congruences \(u\mid X,K\mid Y\) and \(2^j (X/u)^2-C_j-A_j x_0=0\bmod A_j S\), where \(S=8192\cdot3^{14}\). They reconstruct the seed \(x=(2^j(X/u)^2-C_j)/A_j\) on the required branch. The second square follows from the original eliminated equation, not from a second choice of seed. Adding any multiple of the unit order modulo the verification modulus preserves the certificate and produces arbitrarily large positive seeds. The certificates do not assert shorter or even any smaller fresh joins at these two landing pairs.

The earlier (5,12) case is rational and everywhere \(p\)-adically integral but globally not integral. For example, the displayed two-root equation in that case has the rational point \((22175/281,19037/281)\). A local phase on a norm equation does not create an integral orbit on which to attach a phase clock.

## Replay (JavaScript, exact BigInt)

```js

const rows=[
["5,10",3211n,3616n,-4773n],["5,12",10657n,14464n,-18831n],["5,13",27875n,28928n,-81837n],["10,12",10657n,12844n,-2655n],
["10,13",27875n,25688n,-35877n],["12,13",27875n,21314n,-24006n],["5,8",985n,904n,-1215n],["8,10",3211n,3940n,-885n]];
const mod=(x,m)=>(x%m+m)%m;
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function factor(n){let out=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){let e=0;while(n%p===0n){n/=p;e++;}out.push([p,e]);}if(n>1n)out.push([n,1]);return out;}
function crt(x,m,y,p){let j=0n;while(mod(x+m*j,p)!==y)j++;return x+m*j;}
function roots(D,N){let roots=[0n],M=1n;for(const [p,e] of factor(N)){const l=[];const q=p**BigInt(e);for(let z=0n;z<q;z++)if(mod(z*z-D,q)===0n)l.push(z);roots=roots.flatMap(x=>l.map(y=>crt(x,M,y,q)));M*=q;}return roots;}
function cf(D,N,z){
 const S=BigInt(Math.floor(Math.sqrt(Number(D))));if(S*S>=D||(S+1n)**2n<=D)throw Error("sqrt");
 let P=-z,Q=N,h=1n,k=0n,H=0n,K=1n,i=0,seen=new Map,hits=[],small=N;
 for(;;){let key=[P,Q,i%2].join();if(seen.has(key))return {z,pre:seen.get(key),period:i-seen.get(key),hits,small};
 seen.set(key,i);
 let q=floor(P+S+(Q<0n?1n:0n),Q);
 [h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
 P=q*Q-P;Q=(D-P*P)/Q;
 const x=N*h+z*k,y=k,norm=x*x-D*y*y;
 if(norm!==(i%2?1n:-1n)*N*Q)throw Error("identity");
 if(norm===-N)hits.push([i,x,y]);
 const size=Q<0n?-Q:Q;if(size<small)small=size;
 i++;
 if(i>10000)throw Error("cycle");
 }}
function analyze([name,a,b,c]){
 const K=factor(a*b).reduce((s,[p,e])=>s*p**BigInt(Math.floor(e/2)),1n),D=a*b/K**2n,N=-a*c;
 let ds=[1n];for(const [p,e] of factor(N))ds=ds.flatMap(d=>Array.from({length:1+Math.floor(e/2)},(_,k)=>d*p**BigInt(k)));
 const tab=ds.map(d=>({d,states:roots(D,N/(d*d)).map(z=>cf(D,N/(d*d),z))}));
 return {name,a,b,c,K,D,N,tab,Xzero:N%D===0n};
}

const gcd=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;};
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}

const census=rows.map(analyze);
const hitCount=t=>t.tab.flatMap(z=>z.states.flatMap(s=>s.hits)).length;
if(census.some(t=>t.Xzero)||census.map(hitCount).join()!=="0,0,16,0,0,4,0,2")throw Error("norm census");
const t8=census.find(t=>t.name==="8,10");
const R=t8.tab.flatMap(({d,states})=>states.filter(s=>s.hits.length).map(s=>s.hits[0].slice(1).map(x=>x*d)));
if(R.map(z=>z.join()).join(";")!=="28405,208;2461355,17992"||unit(t8.D).join()!=="49249,360")throw Error("8/10 representatives");
if(R.some(([x,y])=>y%8n!==0n||mod((3n*x)**2n,32n)!==1n))throw Error("8/10 frozen bit");
if(mod(985n*4091n+1085n-256n,8192n)!==0n||
 mod(1019n+512n*3n**14n*14n,8192n)!==8187n)throw Error("8/10 mismatch");
const certs=[
["5,13",5,113n,85n,203925n,21257640n,[18008697289626458961461397250n,50734763773610780517650785n]],
["12,13",12,10657n,13349n,1068347n,2657205n,[45991060386863781512450716977387766531572181309216776207189169907525956747788357664143593316656017140481071148038850n,9434165888624350955170217413382745570217630487843381141690389894308537629217100720263346519278448945597607631815n]]
];
for(const [name,j,A,C,k,L,point] of certs){
 const t=census.find(t=>t.name===name),{a,K,D,N}=t;
 const S=8192n*3n**14n,X0=1019n+512n*3n**14n*12n,B=1n<<BigInt(j),M=a*a*K*A*S;
 const u=unit(D);
 if(point[0]**2n-D*point[1]**2n!==-N)throw Error("witness norm");
 // Check a witness exponent (the only claim about L in the text is the
 // exhibited congruences; use the full unit order for automatic repetition).
 const [x,y]=mul(point,pow(u,k,D,M),D,M);
 if(x%a!==0n||y%K!==0n||mod(B*(x/a)**2n-C-A*X0,A*S)!==0n)throw Error("witness landing congruence");
 if(k<=0n||L<=k)throw Error("exponent");
}
console.log(census.map(t=>[t.name,hitCount(t)]));

```