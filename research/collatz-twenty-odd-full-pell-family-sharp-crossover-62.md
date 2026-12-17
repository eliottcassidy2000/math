# The full twenty-odd square-rival family crosses at shortcut 62

On the [marked 20-odd length-29 repair ray](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), allow **every** Pell exponent in each cooling class, not just the selected [two bridge cylinders](https://github.com/eliottcassidy2000/math/blob/bfbbfa38365d58d424b0c05eb37b582f9998cea6/research/collatz-twenty-odd-pell-shared-drop-clock-and-survival-crossover.md). The three-halving class can first drop at **34** and the two-halving class at **35**. From 34 through 61 the two-halving class has more survivors; at **62** the three-halving class overtakes it and stays strictly ahead forever. The chosen bridge cylinders have a different crossover (54). These are relative natural densities in the Pell exponent register at a fixed time cutoff; they do not give the density of joins or rule out infinite positive ascents.

## Exposure times for the full square-root register

The [20-odd register isometry](https://github.com/eliottcassidy2000/math/blob/8068e32d108927ec4c3eacbae5c8e2754135b77d/research/collatz-twenty-odd-double-square-both-cooling-branches-unbounded-drop.md) makes the chord root \(c\) uniform at every dyadic precision. With \(j=v_2(c)\), \(c^2\) is uniform on a single class modulo \(2^{2j+3}\). Since the seed is \(2^{20}(4c^2+5)/3490978705-1\), this pins \(2j+25\) parity bits and exposes a full fair register afterward. The three-halving class is \(j=0\); in the two-halving class \(j\ge1\) has conditional weight \(2^{-j}\). This is the same valuation split as in the [14-odd calculation](https://github.com/eliottcassidy2000/math/blob/fb40a3464565c94738af6c83352cc83775fb965f/research/collatz-fourteen-odd-pell-exact-drop-law-single-crossover.md), but neither the early drops nor the crossover transfer numerically.

For \(j\ge16\), the first 54 bits match the virtual \(c=0\) seed: the seed difference has valuation \(22+2j\ge54\). They all drop first at 54 and have total conditional weight \(2^{-15}\). Of the other strata, only \(j=14\) drops before exposing a fair register; it drops at step 53. These are coefficient crossings, which give the actual first-drop density since only finitely many positive lifts of a fixed prefix can differ from its coefficient comparison.

## Exact comparison

Starting from the exposed states, evolve the odd count with the two fair parity bits and kill a state whenever \(3^s<2^t\). Charge unexposed strata at their exact weights. At time 62 every stratum has either entered the common kernel or dropped, and the replay proves **all** upper-tail inequalities in the surviving accumulated-odd count, including strict total-survival inequality. Couple both branches by giving them the same future parity bits; the survivor transition is monotone in odd count. Strictness at every later finite time follows from the positive probability of an all-odd continuation of the unmatched survivor mass. At the first exposure \(j=0\) has \((t,s)=(25,21)\) and \(j=1\) has \((27,22)\). Beginning with as many free odds as needed, then taking all even moves, shows both branches admit every Beatty jump \(1+\lfloor s\log_2 3\rfloor\) for \(s\ge22\) on arbitrarily large positive lifts.

## Exact replay

```js

const H=201, p2=Array.from({length:H+100},(_,i)=>2n**BigInt(i)),
 p3=Array.from({length:H+1},(_,i)=>3n**BigInt(i));
function inv(a,m){let b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return (u%m+m)%m;}
function word(c,h){
 const M=p2[h],u=(4n*c*c+5n)*inv(3490978705n,M)%M;
 let n=(1048576n*u+M-1n)%M,s=0,d=0;
 for(let i=1;i<=h;i++){
   const b=n%2n;s+=Number(b);n=b?(3n*n+1n)/2n:n/2n;
   if(!d&&p3[s]<p2[i])d=i;
 }
 return [s,d];
}
const d0=word(0n,H)[1],j0=Math.max(1,Math.ceil((d0-22)/2));
const C=Array.from({length:j0},(_,j)=>[j,2*j+25,...word(1n<<BigInt(j),2*j+25)]);
const A=Array.from({length:H+1},()=>Array(H+1).fill(0n)),B=Array.from({length:H+1},()=>Array(H+1).fill(0n));
for(const [j,h,s,d] of C)if(!d)(j?B:A)[h][s]+=p2[h-j];
for(let t=1,s0=0;t<=H;t++){
 while(p3[s0]<p2[t])s0++;
 for(const X of [A,B])for(let s=s0;s<=t;s++)X[t][s]+=X[t-1][s]+(s?X[t-1][s-1]:0n);
}
const sum=a=>a.reduce((x,y)=>x+y,0n),J=j0+4;
function S(t,b){
 let z=sum((b?B:A)[t])<<BigInt(J);
 for(const [j,h,s,d] of C)if((b?j>0:j===0)&&(d?t<d:t<h))z+=p2[t+J-j];
 if(b&&t<d0)z+=p2[t+J+1-j0];
 return z;
}

if(d0!==54||j0!==16||JSON.stringify(C.filter(r=>r[3]).map(([j,h,s,d])=>[j,d]))!=="[[14,53]]")throw Error("fixed strata");
if(C.some(([j,h,s,d])=>(d||h)>62))throw Error("unexposed strata");
for(let t=0;t<=62;t++){
 const sign=S(t,1)>S(t,0)?1:S(t,1)<S(t,0)?-1:0;
 if(sign!==(t<34?0:t<62?1:-1))throw Error("crossover");
 if(t<34&&(S(t,0)!==p2[t+J]||S(t,1)!==p2[t+J]))throw Error("early drop");
}
if(S(34,1)!==p2[34+J]||S(35,1)>=p2[35+J])throw Error("two-halving first drop");
let a=0n,b=0n;for(let j=62;j>=0;j--){a+=A[62][j];b+=B[62][j];if(a<b)throw Error("domination");}
if(a<=b)throw Error("strictness");
for(const t of [34,35,54,61,62,90,201])console.log(t,...[1,0].map(b=>Number(S(t,b))/Number(p2[t+J])));
```
