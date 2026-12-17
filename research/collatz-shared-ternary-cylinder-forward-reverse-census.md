# Marked forward–reverse Collatz certificates share one ternary address

Let T(n) be n/2 for n even and (3n+1)/2 for n odd. If n is the least positive integer outside the component of 1, then every positive ancestor of any iterate of n is at least n. A smaller fresh branch meeting the orbit therefore certifies n by induction even when the forward orbit has not dropped.

## Exact compiler, including the carry

Fix a length-H forward parity word (one seed residue r mod 2^H), and keep n=r+2^H z throughout. At landing i the orbit is U_i+B_i z, with U_i=T^i(r), B_i=2^(H−i)3^t and t the odd count so far. A candidate incoming word of length k and s odd steps has affine form (3^s x+C)/2^k. Thus its putative root is

    x = (D+2^k B_i z)/3^s,     D = 2^k U_i−C.

If 3^min(s,t) does not divide D, reject. Otherwise this is one residue class for z modulo 3^max(0,s−t); no new local seed is allowed. The integrality condition also guarantees every step has the stated parity: the original affine word fixes its unique seed residue mod 2^k, by oddness of 3^s.

Now keep only the real interval imposed by 1≤x<n and the forward pre-drop inequalities T^j(n)≥n for 0≤j≤i. They are all ordinary affine inequalities in z. For a fresh meeting at i>0 require that the last step on the incoming candidate differ in parity from the marked incoming step; the two valid predecessors (if both exist) are distinct. At i=0 either incoming type is allowed. Thus the exact certificate is a residue cylinder **intersected with a real interval**. A CRT or Pell module can test the same marked z; it must not choose its own z. When finite bounds are removed, the slope test for a smaller root is 2^k 3^t < 2^i 3^s. Equality can occur only at k=i and s=t; then a distinct candidate must have the same coefficient of x but may have different C. For the asymptotic audit below, those cases were checked separately by retaining the exact intercept test. Whole-prefix finite exceptions are handled by the exact interval above.

## Census for bounded certificates

The following counts use only landings in the first H steps with no forward drop and fresh reverse ancestry of up to R steps. They count residue classes with sufficiently large seeds, not actual nonconvergent integers.

The all-shortcuts replay at (H,R)=(8,6) finds 13,851 classes surviving forward descent. After the reverse certificates only 6,336 remain. Of the reverse eliminations, 1,188 require looking beyond landing 0. Example: 186,624,063 stays above its starting height for eight steps, and its first eligible meeting in this bank is at landing 8 (531,441,182), with smaller ancestor 139,968,047, reached in six reverse steps. Replay both directions on the same integer.

This does not prove coverage of every stabilized address. The use of the compiler is to target the surviving cylinders with longer or different witnesses, while keeping first crossings and arithmetic joins separate.

### Exact residue census

| Forward H | Reverse R | Forward survivors | Survivors after fresh joins | Total classes |
|---:|---:|---:|---:|---:|
| 4 | 4 | 243 | 135 | 1296 |
| 8 | 6 | 13851 | 6336 | 186624 |
| 12 | 8 | 1482786 | 491265 | 26873856 |
| 16 | 8 | 13869954 | 4833432 | 429981696 |

The last row removes 9,036,522 of 13,869,954 forward survivors; 2,700,864 of those removals are not possible at the root landing with this budget. An independent direct reverse-tree pass at H=8,R=6 on one large representative of every class gave the same 6,336 survivors.

```js
const replay=(()=>{
function audit(H,R) {
 const P=Array.from({length:Math.max(H,R)+1},(_,i)=>3**i);
 function words(h){ const out=[];for(let r=0;r<2**h;r++){
   let u=r,b=0,s=0;const pref=[[0,0,0,0]];
   for(let j=0;j<h;j++){const e=u&1;u=e?(3*u+1)/2:u/2;b=e?3*b+2**j:b;s+=e;pref.push([u,b,s,e]);}
   out.push({r,pref});
 }return out;}
 const W=words(R).filter(w=>w.pref[R][3]===1); // shorter words also generated below
 const packets=[];for(let k=1;k<=R;k++)for(const w of (k===R?W:words(k).filter(w=>w.pref[k][3]===1))) {const [u,b,s,e]=w.pref[k];packets.push([k,b,s,e]);}
 // At a landing with an odd incoming edge, a fresh reverse branch starts even instead.
 for(let k=1;k<=R;k++)for(const w of words(k).filter(w=>w.pref[k][3]===0)){const [u,b,s,e]=w.pref[k];if(s)packets.push([k,b,s,e]);}
 const inv=(a,m)=>{let t=0,nt=1,r=m,nr=a%m;while(nr){const q=Math.floor(r/nr);[r,nr]=[nr,r-q*nr];[t,nt]=[nt,t-q*nt];}return (t%m+m)%m;};
 const iv=Array.from({length:H+R+1},(_,j)=>P.map(m=>m===1?0:inv(2**j,m)));
 let fw=0,remaining=0,zero=0,all=0;const byJ=new Array(H+1).fill(0);
 const board=new Uint8Array(P[R]);
 for(const w of words(H)){
   if(w.pref.slice(1).some((p,i)=>P[p[2]]<2**(i+1)))continue;
   fw++;board.fill(0);let left=P[R];
   for(let i=0;i<=H&&left;i++){
     const [u,b,t,e]=w.pref[i];
     for(const [k,c,s,l] of packets){if(i&&l===e)continue;
       const D=2**k*u-c;if(2**k*P[t]>2**i*P[s] || (2**k*P[t]===2**i*P[s] && D>=w.r*P[s]))continue;
       if(D%P[Math.min(t,s)])continue;
       const m=P[Math.max(0,s-t)];let a=m===1?0:((-D/P[t]*iv[k+H-i][s-t])%m+m)%m;
       for(let j=a;j<board.length;j+=m)if(!board[j]){board[j]=1;left--;byJ[i]++;}
     }
   }
   if(!left)zero++;if(left===P[R])all++;remaining+=left;
 }
 return {H,R,fw,remaining,den:2**H*P[R],zero,all,byJ};
}
return [[4,4],[8,6],[12,8],[16,8]].map(([H,R])=>audit(H,R));
})();
if(replay.map(x=>x.remaining).join()!=="135,6336,491265,4833432")throw Error(JSON.stringify(replay));
console.log(replay);
```
