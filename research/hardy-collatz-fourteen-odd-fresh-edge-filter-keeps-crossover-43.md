# The fourteen-odd crossover stays at 43 after the fresh-parent gate

Yes: the full [14-odd square-rival Pell family](https://github.com/eliottcassidy2000/math/blob/fb40a3464565c94738af6c83352cc83775fb965f/research/collatz-fourteen-odd-pell-exact-drop-law-single-crossover.md) still crosses at step **43** when we count only landings that (i) are before the first drop and (ii) admit a fresh incoming parent. The two-halving class has greater eligible mass at steps **25–42**. The three-halving class has greater eligible mass at **every finite step ≥43**. There are earlier oscillations, so 43 is the final crossover, not the first comparison of eligible masses. The denominator for each fraction includes the whole corresponding cooling class, not just its surviving members.

Use the [twenty-odd two-state extension](https://github.com/eliottcassidy2000/math/blob/30f2e79c623c8f31b0bacd58a18d4bfc660561bd/research/hardy-collatz-twenty-odd-eligible-landing-crossover-and-fatal-tail.md): the terminal halving run has parity r, an odd shortcut resets r=0, and an even shortcut toggles it. An eligible landing is exactly a survivor with r=0. Each exposed valuation component enters the same shared fair kernel at its actual (odd count,r). Before that time its exact fixed word sets r. The large-valuation tail (v₂(c)≥26) has **47 eligible pre-drop landings through step 66** and then drops at step 67. (Including the already-dropped position adds step 67 to the algebraic eligibility count.)

The inequalities for steps 25–69 are exact integer counts. At step 69, all unexposed strata have entered or dropped. In **each** r-slice of the live odd-count distribution, the three-halving class has larger total mass and every upper tail is at least as large as in the two-halving class. For fixed r a common future parity suffix determines eligibility without consulting the initial odd count, while survival is monotone in that count. The comparison therefore persists for all later finite times; the all-odd continuation gives strictness. This reasoning handles the same-history fresh-edge flag, not a square-chord gate that reads additional dyadic seed digits. It does not give a density of smaller joins.

```js


const H=69, p2=Array.from({length:H+100},(_,i)=>2n**BigInt(i)),
 p3=Array.from({length:H+1},(_,i)=>3n**BigInt(i));
function inv(a,m){let b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return (u%m+m)%m;}
function word(c,h){
 const M=p2[h],u=(4n*c*c+5n)*inv(4848505n,M)%M;
 let n=(16384n*u+M-1n)%M,s=0,d=0;
 for(let i=1;i<=h;i++){
   const b=n%2n;s+=Number(b);n=b?(3n*n+1n)/2n:n/2n;
   if(!d&&p3[s]<p2[i])d=i;
 }
 return [s,d];
}
const d0=word(0n,H)[1],j0=Math.max(1,Math.ceil((d0-16)/2));
const C=Array.from({length:j0},(_,j)=>[j,2*j+19,...word(1n<<BigInt(j),2*j+19)]);

function word2(c,h){const M=p2[h],u=(4n*c*c+5n)*inv(4848505n,M)%M;let n=(16384n*u+M-1n)%M,s=0,d=0,r=0,w='';for(let i=1;i<=h;i++){const b=n%2n;w+=b;r=b?0:r^1;s+=Number(b);n=b?(3n*n+1n)/2n:n/2n;if(!d&&p3[s]<p2[i])d=i;}return [s,d,r,w];}
const J=30,B=Array.from({length:H+1},()=>Array.from({length:H+1},()=>[0n,0n])),A=Array.from({length:H+1},()=>Array.from({length:H+1},()=>[0n,0n]));
const C2=Array.from({length:j0},(_,j)=>[j,2*j+19,...word2(1n<<BigInt(j),2*j+19)]);
for(const [j,h,s,d,r] of C2) if(!d)(j?B:A)[h][s][r]+=p2[h-j];
const v=word2(0n,67)[3];let phase=0,elig=[];for(let i=0;i<v.length;i++){phase=v[i]==='1'?0:phase^1;if(!phase)elig.push(i+1);}
const out=[];let prev=null;
for(let t=1;t<=H;t++){
 for(const X of [A,B])for(let s=0;s<=t;s++)if(p3[s]>p2[t]){
   if(s)X[t][s][0]+=X[t-1][s-1][0]+X[t-1][s-1][1];
   X[t][s][0]+=X[t-1][s][1];X[t][s][1]+=X[t-1][s][0];
 }
 const P=[0n,0n];let all=true;
 for(let s=t;s>=0;s--)for(let r=0;r<2;r++){P[r]+=A[t][s][r]-B[t][s][r];if(P[r]<0n)all=false;}
 let N=P[0]<<BigInt(J);
 for(const [j,h,s,d,r,w] of C2)if(d?t<d:t<h)if(!word2(1n<<BigInt(j),t)[2])N+=(j?-1n:1n)*p2[t+J-j];
 if(t<67&&elig.includes(t))N-=p2[t+J+1-j0];
 let sign=Math.sign(Number(N));out.push([t,sign,String(N),P.map(String),all]);if(t>=54)prev=sign;
 if(t>=69&&all)break;
}
if(d0!==67||j0!==26||elig.length!==48)throw Error('fixed tail');
if(out.slice(24,42).some(x=>x[1]!==-1)||out.slice(42).some(x=>x[1]!==1))throw Error('sign');
if(out[41][2]!=='-10411759388527165440'||out[42][2]!=='8048495484064497664'||out.at(-1)[0]!==69||!out.at(-1)[4]||out.at(-1)[3].some(x=>BigInt(x)<=0n))throw Error('tail dominance');

```
