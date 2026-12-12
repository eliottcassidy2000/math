# A finite order-87 test transfers the period-three Erdős #151 palette to infinitely many circulants

Extend [Riemann's order-24 palette](https://github.com/eliottcassidy2000/math/commit/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28). Suppose an 8-regular K4-free circulant on n=3m is given by four opposite pairs of nonzero, non-involutory steps. If gcd(m,210)=1, it has a two-color edge palette with no monochromatic triangle, using just the step and starting point mod 3. The same holds for every prime m other than 3 and for every n<=123 with 3 exactly dividing n. This is an infinite-family result for #151 by the same red-graph reduction as Riemann, not a resolution of general #151.

## Transfer of the local equations

If no step has order three, Riemann's distance palette applies (9 does not divide n). Otherwise write the four oriented steps as t=m and s_1,s_2,s_3. Use CRT coordinates Z/3 x Z/m. The second coordinate of t is zero. The second-coordinate equalities of signed words of length at most three, when compared to zero, are the vanishing forms v.x=0, where x=(s_1,s_2,s_3) in Z/m and integer v has l1-norm at most 3. The first coordinates are kept fixed, including that of t. The resulting data determine the step identities and all link adjacencies between the eight signed neighbors of 0. They also determine the phase of every oriented edge in a triangle: translate its root to phase 0, 1 or 2, and add the first coordinate of each signed offset. They therefore determine both K4-freeness and the entire satisfiability instance for the mod-3 palette.

Let W be the rational linear span of the vanishing forms. Choose independent actual vanishing forms as a row basis. On their row rank there is a nonzero square minor, and every nonzero square minor of such rows has prime factors among 2,3,5,7. In ranks one and two this follows from |entry|<=3 and |minor|<=9. For rank three the literal list of possible absolute determinants is

    0,1,2,3,4,5,6,7,8,9,10,12,15,18,27.

The included finite determinants replay has only 31^3 triples of signed representatives. If gcd(m,210)=1, the chosen minor is a unit in Z/m. Thus every integer form in W vanishes at x, by solving for its row coefficients with that minor and clearing its denominator. So the true short relations are exactly the short forms in W.

Now reduce the basis modulo 29; its rank is unchanged. On its annihilator over F_29, each short form outside W cuts out a proper hyperplane, since the augmented rows also have a minor of the same rank mod 29 as over Q. There are only 25 primitive short directions up to sign, and nonprimitive forms give no extra hyperplanes. The union of these proper hyperplanes has size at most 25/29 of the annihilator. (When the annihilator is zero-dimensional there are no nonvanishing forms to avoid.) Choose a point off that union. This has exactly the original short relations. Lift the point to Z/87 matching the three original phases of s_i. Take the order-three step in Z/87 to have the original phase of t (one of +29,-29). The signed steps stay distinct, nonzero, and non-involutory because these exclusions are short equations. Changing a step representative from s to -s merely reindexes its three color positions by a phase translation. The order-87 palette thus transfers back to the original graph, including its labels and phase convention.

## Finite certificate

Among the 11,480 step sets containing the order-three step at order 87, exactly 11,382 are K4-free; every one is certified by phase-color search. This certificate alone covers every m coprime to 210. For the smaller prime cases not covered by the coprimality theorem, the same replay handles m=5 and 7; m=2 has too few steps, and m=3 is excluded from the prime assertion. The extended finite sweep through n=123 tests 243,474 step sets containing the order-three step at orders divisible by 3 but not 9; all 241,459 K4-free cases pass. At these orders step sets not containing that step are handled by the distance result.

The K4 test detects a triangle in the link of 0: when the last edge of some link triangle is added, its endpoints already have a common neighbor. Color constraints are not-all-equal clauses on 12 bits. The recursive search only forces a last bit when an already-colored monochromatic pair demands it, then branches on a remaining clause. Color complement permits the first bit to be fixed. Nothing depends on finding the least-period palette.

```js
function audit(n,m){
const seq=Array.from({length:(n-1)>>1},(_,i)=>i+1),M=1<< (4*m),h=n/3;
let total=0,kfree=0,yes=0,fail=[], pats=new Set(); 
function test(s){total++;
 const D=new Int16Array(n).fill(-1);s.forEach((v,i)=>{D[v]=2*i;D[n-v]=2*i+1});
 const V=s.flatMap(x=>[x,n-x]), A=new Uint8Array(8), tri=[];
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){const diff=(V[j]-V[i]+n)%n,k=D[diff];if(k<0)continue;if(A[i]&A[j])return;A[i]|=1<<j;A[j]|=1<<i;tri.push([i,j,k]);}
 kfree++;
 const T=new Set();
 for(let p=0;p<m;p++)for(const [i,j,k] of tri){
 const u=p+V[i],v=p+V[j];
 let a=m*(i>>1)+(i%2?u:p)%m,b=m*(j>>1)+(j%2?v:p)%m,c=m*(k>>1)+(k%2?v:u)%m;
 T.add((1<<a)|(1<<b)|(1<<c));}
 const a=[...T].sort((a,b)=>a-b),key=a.join();
 pats.add(key);
 function dfs(known,bits){
  for(let changed=true;changed;){changed=false;
   for(const t of a){
    const p=t&known, u=t^p,x=p&bits;
    if(x&&x!==p)continue;
    if(!u)return false;
    if(p&&!(u&(u-1))){known|=u;if(!x)bits|=u;changed=true;}
   }
  }
  let score=-1,bit=0; for(const t of a){const p=t&known,x=p&bits;if(x&&x!==p)continue;if(p>0||!bit){const d=p?1:0;if(d>score){score=d;bit=(t&~known)&-(t&~known);}}}
  if(!bit)return true;
  return dfs(known|bit,bits)||dfs(known|bit,bits|bit);
 }
 if(dfs(1,0))yes++;else if(fail.length<10)fail.push(s);
}
for(let i=0;i<seq.length;i++)for(let j=i+1;j<seq.length;j++)for(let k=j+1;k<seq.length;k++){const s=[seq[i],seq[j],seq[k]];if(s.includes(h))continue;test([...s,h].sort((a,b)=>a-b));}
return {n,m,total,kfree,yes,fail,pats:pats.size};
}
const V=[];
for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let c=-3;c<=3;c++){
 const x=[a,b,c];if(Math.abs(a)+Math.abs(b)+Math.abs(c)<=3&&x.find(z=>z)>0)V.push(x);
}
const det=new Set;
for(const [a,b,c] of V)for(const [e,f,g] of V)for(const [h,i,j] of V)
 det.add(Math.abs(a*(f*j-g*i)-b*(e*j-g*h)+c*(e*i-f*h)));
if([...det].sort((a,b)=>a-b).join()!= "0,1,2,3,4,5,6,7,8,9,10,12,15,18,27")throw Error("minors");
const sum=[0,0,0];
for(let n=12;n<=123;n+=3)if(n%9){
 const x=audit(n,3);if(x.kfree!==x.yes)throw Error(JSON.stringify(x));
 sum[0]+=x.total;sum[1]+=x.kfree;sum[2]+=x.yes;
}
console.log({certificate:audit(87,3),sum});
```

The modular transfer leaves out large m with the listed bad prime factors, and does not address orders divisible by nine with a step of order three (where mod 3 alone cannot see the three distinct positions in such a triangle).
