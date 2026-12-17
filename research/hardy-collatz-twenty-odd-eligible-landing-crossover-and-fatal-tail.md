# Fresh-parent eligibility on the full twenty-odd Pell families

The high-valuation tail questioned in the [full-family survival calculation](https://github.com/eliottcassidy2000/math/blob/9bbcf635107a2649c2aec62b62d3ed7617b86643/research/collatz-twenty-odd-full-pell-family-sharp-crossover-62.md) has an exact incoming-edge pattern. In the asymptotic parity model every chord root divisible by 2^16 has the same 54-bit prefix as the virtual root zero. Before its first drop, **37 of 53 named landings have a fresh incoming edge**. Their addresses are steps 1–20, 22, and every odd step from 23 through 53. This test says only that a fresh parent exists, not that a smaller source reaches it.

For the **full** two cooling classes, count seeds that are both still surviving and eligible at the landing, relative to their original positive exponent cylinders. The three-halving branch is strictly behind from steps 35 through 61, and **strictly ahead at 62 and every later finite step**. Earlier times do not have a single ordering (the exact finite signs are in the replay). The unconditional-survival crossover at 62 therefore persists after the eligibility filter. On just the two selected [bridge cylinders](https://github.com/eliottcassidy2000/math/blob/bfbbfa38365d58d424b0c05eb37b582f9998cea6/research/collatz-twenty-odd-pell-shared-drop-clock-and-survival-crossover.md) the filter delays their step-54 crossover by one step: at 54 the eligible mass difference is −21870/2^29, at 55 it is +581768/2^30, and at 56 the two trailing-parity slices separately have ordered odd-count tails, so the lead is also permanent there.

## The shared-history proof

Use [the fresh-parent criterion](https://github.com/eliottcassidy2000/math/blob/894d065c1fceff73756f7511467d73d0da72b415/research/heraclitus-collatz-late-landing-exact-no-fresh-edge-envelope.md): the sole obstruction is an odd positive terminal run of halvings. Track that parity alongside the total odd count. An odd move resets it, an even move toggles it. At each fixed exposure, use the actual fixed prefix to initialize both coordinates; the future suffix remains fair by the existing dyadic register theorem. The virtual 54-bit word is
```
111111111111111111110010101010101010101010001010101000
```
so its edge-eligible contribution is an exact atom of weight 2^(−15) in the two-halving class at the indicated steps, not a separately averaged ternary phase.

At step 62 the **two trailing-parity slices separately** have all three-halving minus two-halving upper tails of live odd count nonnegative, and each has strictly positive mass. Fix an incoming parity and give each comparison the same future word. Eligibility at its terminal landing then depends on that parity and the shared word alone. For such a word, survival is monotone in the initial accumulated odd count. Summation by parts proves dominance, and an all-odd future word retains positive unmatched eligible mass. This works for a named landing or a deterministic suffix gate independent of starting height marks; it does not transport tests that also use a seed/chord residue.

## Exact replay

```js


const H=62, p2=Array.from({length:H+100},(_,i)=>2n**BigInt(i)),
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

function word2(c,h){const M=p2[h],u=(4n*c*c+5n)*inv(3490978705n,M)%M;let n=(1048576n*u+M-1n)%M,s=0,d=0,r=0,w='';for(let i=1;i<=h;i++){const b=n%2n;w+=b;r=b?0:r^1;s+=Number(b);n=b?(3n*n+1n)/2n:n/2n;if(!d&&p3[s]<p2[i])d=i;}return [s,d,r,w];}
const J=20,B=Array.from({length:H+1},()=>Array.from({length:H+1},()=>[0n,0n])),A=Array.from({length:H+1},()=>Array.from({length:H+1},()=>[0n,0n]));
const C2=Array.from({length:j0},(_,j)=>[j,2*j+25,...word2(1n<<BigInt(j),2*j+25)]);
for(const [j,h,s,d,r] of C2) if(!d)(j?B:A)[h][s][r]+=p2[h-j];
const v=word2(0n,54)[3];let phase=0,elig=[];for(let i=0;i<v.length;i++){phase=v[i]==='1'?0:phase^1;if(!phase)elig.push(i+1);}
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
 if(t<54&&elig.includes(t))N-=p2[t+J+1-j0];
 let sign=Math.sign(Number(N));out.push([t,sign,String(N),P.map(String),all]);if(t>=54)prev=sign;
 if(t>=62&&all)break;
}
const target=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,1,-1,1,-1,1,0,1,-1,1,1,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,1];
if(out.map(x=>x[1]).join()!==target.join()||!out.at(-1)[4]||out.at(-1)[0]!==62)throw Error('tail domination');
if(v!=="111111111111111111110010101010101010101010001010101000"||elig.length!==37)throw Error('fatal tail');

let D=Array.from({length:24},()=>[0n,0n]);D[20][1]=1n;D[21]=[-3n,1n];D[22][0]=1n;
for(let t=28;t<=56;t++){
 const N=Array.from({length:D.length+1},()=>[0n,0n]);
 for(let k=0;k<D.length;k++){
  if(3n**BigInt(k)>2n**BigInt(t))for(let q=0;q<2;q++)N[k][q^1]+=D[k][q];
  if(3n**BigInt(k+1)>2n**BigInt(t))N[k+1][0]+=D[k][0]+D[k][1];
 }D=N;const z=D.reduce((x,y)=>x+y[0],0n);
 if(t===54&&z!==-21870n||t===55&&z!==581768n)throw Error('bridge sign');
}
for(let k=D.length-1,u=0n,w=0n;k>=0;k--){u+=D[k][0];w+=D[k][1];if(u<0n||w<0n)throw Error('bridge tails');}
```
