# Least nonlinear hidden-shape witnesses when the parent cofactor is prime

**FINITE-EXACT.** In the hard 131→263 double-minus phase with X=(P+263)/4=786U, gcd(U,786)=1, place two additional conditions: the companion row has exactly three decompositions and the stripped parent denominator (T=(P+131)/12=262U-11) is prime. For the two nonlinear exponent signatures, the least prime inputs in this **prime-parent subfamily** are:

| Signature | U | Least P |
|---|---|---:|
| (3,2) | 31³·68659² | 441532388223707761 |
| (5) | 25726711⁵ | 35432669791705717853588389608645759028081 |

Their primalities and full row counts (1,3) were already certified by [Euclid's paired witnesses](https://github.com/eliottcassidy2000/math/commit/31607412664ad8fa157c175adba6554adba482be). What is new here is minimality under a **prime** stripped parent. In particular this does not supersede the much smaller [least (3,2) witness without the extra condition](https://github.com/eliottcassidy2000/math/commit/e898bf397a0eccae103986997a3a91e4e290108a): its stripped parent is composite. Nor is an exact count of one in the parent assumed to imply primality of that cofactor.

## Separate the parent clock from the companion clock

The hard input phase gives (U≡26mod35) and (U≡22mod263). Since the frozen 3-adic exponent of the companion is exactly one, (3\nmid U). If T is prime it is larger than 3 for these shapes and cannot vanish mod3, so (T≡U+1mod3) forces (U≡1mod3). This is the additional parent register. It suggests the [residue-tree Atlas practice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) of reading a new phase before comparing fiber counts.

Modulo sign at 263, use the [known marked support](https://github.com/eliottcassidy2000/math/commit/3d6520a44022278e4f794f0bfd11ad3ed196bfce) in the 131-clock. A candidate log word must hit the support only at the zero and the two synchronized centered choices. For (3,2), every cube-factor log a forces square-factor log b=(46−3a)/2 mod131; exactly fifteen log pairs survive. Enumerate the cube factor q only as far as (q^3 13^2≤U_{max}). For each q, the complete CRT modulus for the possible square bases is (3·35·263=27615). For the fifth power there is a unique base residue, 17146 mod27615. Factors 2,3,5,7,131,263 are excluded by the prescribed arithmetic; 11 is excluded by the prime-parent condition (11 dividing U would force 11 dividing T, and T>11). Thus the lower bound 13 for both prime factors in the capped scan is valid.

After exact trial division of the cofactor primes, the fifth-power list has 122 entries and the mixed list has eleven (every mixed cube factor is 31). Every smaller candidate has a **base-2 Fermat compositeness witness** for T or P: 111 at T and ten at P for the fifth power; nine at T and one at P for the mixed shape. These are modular failures, not probable-prime assertions. Only the already certified endpoints survive. The replay makes no assertion about infinitely many inputs of either shape.

~~~js

const M=27615,R=131, U53=25726711n**5n,U32=31n**3n*68659n**2n;
const bad=new Set([0,1,2,46,47,48,49,50].flatMap(x=>[x,(R-x)%R]));
const log=[];for(let j=0,z=1;j<R;j++,z=z*2%263){log[z]=j;log[263-z]=j;}
function invisible(e,g){
 function walk(k,s,zero,up,down){if(k===e.length)return !bad.has((s%R+R)%R)||zero||up||down;
  for(let j=-e[k];j<=e[k];j++)if(!walk(k+1,s+j*g[k],zero&&j===0,up&&j===e[k],down&&j===-e[k]))return false;
  return true;
 }return walk(0,0,true,true,true);
}
const logPairs=Array.from({length:R},(_,a)=>(46-3*a+3*R)*66%R).map((b,a)=>invisible([3,2],[a,b])?b:-1);
function Uok(U){return U%35n===26n&&U%263n===22n&&U%3n===1n;}
function trial(n){if(n<2)return false;if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
function extra(n){return n!==131&&n!==263&&n!==11&&trial(n);}
const pow=(a,k,n)=>{let z=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const fermat=(n,a)=>pow(BigInt(a),n-1n,n)!==1n;
const reject=(P,T)=>{
 for(let a=2;a<=17;a++)if(fermat(T,a))return ["T",a];
 for(let a=2;a<=17;a++)if(fermat(P,a))return ["P",a];
 return null;
};
function classify(q,s,U){
 const P=3144n*U-263n, T=262n*U-11n;
 return [q,s,String(P),String(T),reject(P,T)];
}
const fifth=[], mixed=[];
const c5=[];
for(let a=1;a<M;a++)if(Uok(BigInt(a)**5n))c5.push(a);
if(c5.join()!=="17146"||!invisible([5],[log[25726711%263]]))throw Error("phase");
for(let a=c5[0];BigInt(a)**5n<=U53;a+=M)
 if(extra(a))fifth.push(classify(a,0,BigInt(a)**5n));
for(let q=13;BigInt(q)**3n*13n**2n<=U32;q+=2){
 if(!extra(q)||logPairs[log[q%263]]<0)continue;
 const q3=BigInt(q)**3n;
 for(let a=1;a<M;a++)if(Uok(q3*BigInt(a)**2n)&&log[a%263]===logPairs[log[q%263]])
  for(let s=a;q3*BigInt(s)**2n<=U32;s+=M)
   if(s!==q&&extra(s))mixed.push(classify(q,s,q3*BigInt(s)**2n));
}
if(logPairs.filter(x=>x>=0).length!==15||fifth.length!==122||mixed.length!==11)throw Error("candidate census");
for(const [rows,q,s,nT,nP] of [[fifth,25726711,0,111,10],[mixed,31,68659,9,1]]){
 const pass=rows.filter(row=>!row[4]);
 if(pass.length!==1||pass[0][0]!==q||pass[0][1]!==s)throw Error("minimum");
 if(rows.filter(row=>row[4]?.join()==="T,2").length!==nT||
    rows.filter(row=>row[4]?.join()==="P,2").length!==nP)throw Error("Fermat rejection");
}
console.log(fifth.filter(x=>!x[4]),mixed.sort((a,b)=>a[1]-b[1]));

~~~
