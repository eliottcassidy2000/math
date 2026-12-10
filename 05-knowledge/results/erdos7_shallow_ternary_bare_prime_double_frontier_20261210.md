# Bare-modulus and prime-double constraints at the shallow Erdős #7 frontier

This combines the [cross-leaf survival product](erdos7_shallow_ternary_geometric_mean_repeating_budget_20261210.md), [the doubled-slot ledger](https://github.com/eliottcassidy2000/math/commit/bcecfe91b226f15a1cc8ae1534a5f40afd67f1d0), and [the stronger uneven-block lower bounds](https://github.com/eliottcassidy2000/math/commit/d11e2bebfd4ef4a4586942b18c1390790eb405e4). All results concern odd distinct covers at ternary depth at most two only.

Let B be the number of genuinely repeating cofactors whose original bare modulus is present, and D the number of **prime** cofactors that give two extras on some live leaf. No prime can double on two different leaves. At the stated lower bounds R for the number of repeating cofactors, the following additional inequalities hold. The two lower bound columns minimize independently, not necessarily at a common placement.

| live leaves | R at current lower bound | B at least | D at least | R if D=0 | R if D≤1 | R if D≤2 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 14 | 11 | 0 | 14 | 14 | 14 |
| 6 | 18 | 17 | 1 | 19 | 18 | 18 |
| 8 | 40 | 36 | 0 | 40 | 40 | 40 |
| 9 | 52 | 52 | 6 | 57 | 54 | 53 |

**In particular, with all nine leaves live, an extremal-budget cover using 52 repeats would require every one as a bare modulus and at least six distinct prime doublings.** Composite doubling is unrestricted in this statement.

## Three global capacities

A prime cofactor of weight w contributes to total prime survival at least one of the following, depending on its category:
- Bare absent: 1−w, because only depths one and two can both occur, and they give at most one extra globally.
- Bare present and never doubles: (1−w)^4, since there are at most four total visits.
- Bare present and may double: (1−2w)(1−w)^2, by the one-double rule.

For a composite the maximum cumulative additive bill is w without a bare rule and 4w with one. At fixed number of labels per category, the extremal relaxation uses the highest weights of primes and composites separately. Among primes, assign the highest weights to possible doubles, then bare single-only, then non-bare. The ratios (1−2w)/(1−w)^2 and (1−w)^3 are both decreasing in w (differentiate, or compare cross-multiplied polynomials), giving the exchange. For composites, allocate the heaviest weights to bare labels because their extra coefficient is three.

Loop over number of prime labels and number of their bare rules. Give as many of those bare primes as allowed a double (this only relaxes the test). Give all remaining permitted bare positions to the heaviest composites. Apply the same strict necessary survival-product inequality as in the prior cross-leaf note. The replay certifies each bound by exact comparison, and the cap tests are monotone in added permitted labels. It does not assume that all extremizing labels can coexist in the configuration. This explains why the tabulated lower bounds can be combined with the independent uneven-block bounds; it does not assume sharpness of either relaxation.

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const cmp=([a,b],[c,d])=>a*d-c*b;
const pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const N=4000, cap=80, tau=f(1463,2000);
const cp=p=>p===5?750:p<25?700:p<100?670:600;
const ps=[], cs=[];
for(let q=5;q<=N;q+=2)if(q%3){
 let n=q, primes=[];
 for(let p=5;p*p<=n;p+=2)if(n%p===0){primes.push(p);while(n%p===0)n/=p;}
 if(n>1)primes.push(n);
 let w=f(1,q);for(const p of primes)w=mul(w,f(1000,cp(p)));
 (primes.length===1&&primes[0]===q?ps:cs).push({q,w});
}
for(const a of [ps,cs]){
 a.sort((x,y)=>cmp(y.w,x.w)>0n?1:cmp(y.w,x.w)<0n?-1:0);
 if(cmp(mul(pow(a[cap-1].w,4),f(N**3)),f(1))<=0n)throw Error("unaccounted tail");
}

const comp=x=>sub(f(1),x);
function rows(P,v,R,B=R,D=R){
 const limit=Math.min(R,B);const prime=[], CP=[f(0)];
 for(let i=0;i<R;i++)CP.push(add(CP[i],cs[i].w));
 for(let i=0;i<=R;i++){
  let pp=[];
  for(let b=0;b<=Math.min(i,limit);b++){
   let z=f(1);
   for(let j=0;j<i;j++){const w=P[j].w;
     z=mul(z,j>=b?comp(w):j<D?mul(comp(mul(f(2),w)),pow(comp(w),2)):pow(comp(w),4));
   }
   pp.push(z);
  }
  prime.push(pp);
 }
 const allowed=[];
 for(let i=0;i<=R;i++)for(let bp=0;bp<prime[i].length;bp++){
   const bc=Math.min(R-i,limit-bp);
   const C=add(CP[R-i],mul(f(3),CP[bc]));
   if(cmp(prime[i][bp],pow(add(comp(tau),mul(C,f(1,v))),v))<0n)allowed.push([i,bp,bc]);
 }
 return allowed;
}
function run(){
 const R0={5:14,6:18,8:40,9:52};
 const out=[5,6,8,9].map(v=>{
   const R=R0[v], p=ps;
   const find=(B,D)=>{for(let m=R;m<=80;m++)if(rows(p,v,m,B??m,D??m).length)return m;};
   const bmin=Array.from({length:R+1},(_,i)=>i).find(B=>rows(p,v,R,B).length);
   const dmin=Array.from({length:R+1},(_,i)=>i).find(D=>rows(p,v,R,R,D).length);
   return {v,R,bmin,dmin,noDoubling:find(null,0),oneDoubling:find(null,1),twoDoubling:find(null,2)};
 });
 const expected=[[5,14,11,0,14,14,14],[6,18,17,1,19,18,18],[8,40,36,0,40,40,40],[9,52,52,6,57,54,53]];
 if(JSON.stringify(out.map(x=>Object.values(x)))!==JSON.stringify(expected))throw Error('bad report');
 console.log(out);
}
run();
```
