# One bounded-weight interval certifies the three-mark hot/cold envelope

Use the actual depth-172 tape near the 248 gap and the combined envelope of the [three-mark theorem](https://github.com/eliottcassidy2000/math/blob/7cb8185ac5c305fae2b0848e4698f96315b9e31c/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md). That theorem certifies the stepped guard if the heights at +16, +41, +98 are their actual 6, 22, 4, respectively, with all other admitted choices unrestricted.

**One positive weighted interval read suffices.** On the contiguous interval [+16,+98] give those three positions weight 1 and every other position weight 8. Subtract the known reference sum and divide by four; this is an integer because all admitted heights keep their mod-four classes. Read its residue modulo 8. A zero result certifies the three required marks and hence all the stepped guard cells.

Indeed the respective mark decrements in units of four lie in {0,1}, {0,1,2,3,4,5}, {0,1}. Their sum lies in [0,7]. All nuisance terms vanish modulo 8 regardless of sign, including the cold increases to eight. The residue is therefore zero iff all three decrements are zero. The modular instrument needs only eight possible answers, though its underlying exact centered weighted sum has 640 distinct answers (every integer from −247 through 392 in divided units). Repeating the read D=2e+s+1 times tolerates e wrong reports and s erasures for this reference certificate. This does not compute the actual guard verdict on every unaccepted input; a failed mark check may still leave a passing guard.

## Sharp modulus for testing these three pins by this modular scheme

Allow arbitrary mark coefficients a,b,c modulo m and require that all nuisance coefficients vanish modulo m. We show m≥8 if a zero residue must force the three pins jointly. Write the residual as ai+bj+ct with binary i,j and 0≤t≤5. For m≤5 some positive t≤5 kills ct. At m=6, avoiding such a t forces c to have order six; the six values ct fill the residue ring, so already i=1 produces a false zero. At m=7 either c=0 (immediate failure) or the six multiples omit one residue. For all nonempty choices of (i,j) to avoid zero, −a,−b,−(a+b) must all equal that one omitted residue. This would force a=b=0, which is impossible. At m=8 all three coefficients one work. This is a sharp **modulus** statement for jointly checking the specified marks with nuisances annihilated, not a lower bound on all exact weighted counters that merely certify the guard or use a more complicated decoder.

The [two-verdict weighted observer](https://github.com/eliottcassidy2000/math/blob/13d6f2cf88b41e11b7ff21dd694c14acaf1ea827/research/heraclitus_gilbreath_joint_main_satellite_weighted_ceiling_eight_20261215.md) needs a different modulo-eight packet to decide the flags on all completions. Here the same modulus instead packages three sufficient certificates in the larger supplied envelope. No assertion about prime realizability of the altered tape is made. The replay re-sieves the strip, builds the exact weighted alphabet by Minkowski sums, and checks the modular separation.

```js


const p0=191913031, lo=p0-7000,hi=p0+8500,bad=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++) for(let m=Math.ceil(lo/d)*d;m<=hi;m+=d)bad[m-lo]=1;
const P=Array.from(bad).flatMap((x,i)=>x?[]:[lo+i]), k=P.indexOf(p0);
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i])), apex=a=>{while(a.length>1)a=step(a);return a[0];};
const out=Array.from({length:261},(_,j)=>apex(P.slice(k+j-80-172,k+j-80+1)));

const Y=out.slice(0,261), G=[], g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let j=-79;j<=180;j++)for(let d=g(j);d<=Math.max(g(j),g(j-1));d++)G.push([j,d]);
const c=[-80,4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61], h=[40,41,42];

const coldSet=new Set(c),hSet=new Set([40,41,42]),picks=new Set([16,41,98]);
let S=new Set([0]),active=0;
for(let i=16;i<=98;i++){
 let v=Y[i+80],D=[0];
 if(hSet.has(i))D=Array.from({length:Math.floor(v/4)+1},(_,j)=>-j);
 else if(v>4)D=[0,-1];
 else if(v===0||v===4)D=(coldSet.has(i)?[0,1,2]:[0,1]).map(j=>j-v/4);
 if(D.length>1)active++;
 let w=picks.has(i)?1:8;
 S=new Set([...S].flatMap(a=>D.map(x=>a+w*x)));
}
if(S.size!==640||Math.min(...S)!==-247||Math.max(...S)!==392||active!==53)throw Error("alphabet");
const unit=[];
for(let m=2;m<=8;m++)for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++){
 let yes=true;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let t=0;t<=5;t++)
  if(i+j+t&&(a*i+b*j+c*t)%m===0)yes=false;
 if(yes)unit.push([m,a,b,c]);
}
if(unit.some(v=>v[0]<8)||!unit.some(([m,a,b,c])=>m===8&&a===1&&b===1&&c===1))throw Error("modulus");
console.log({active,exactAnswerAlphabet:S.size,minimumModulus:8});

```
