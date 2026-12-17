# Sharper prefix cuts with a common projective Pell gate

For the two landing-4 width-83 residual tapes of the [fixed-ascent census](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), the common prime **127873** complements the [dyadic carry gates](https://github.com/eliottcassidy2000/math/blob/ac44c8e400a6e98ef3fc556376e5bc8c32949c54/research/collatz-fixed-83-residual-sharp-prime-and-dyadic-carry-prefilter.md). With the existing exact 2-adic square guard:

| Tape | Final odd counts | Prime gates | Shortest rejected prefix | Example surviving at previous depth |
|---|---|---|---:|---|
| First | all allowed (at least 53) | 127873, 51199 | **78** | 001011 (54 odd) |
| Second | exactly 54 | 127873, 131071 | **73** | 10011010111 (54 odd) |
| Second | all allowed (at least 53) | 127873 alone | 79 | 01011 (53 odd) |

The first two cutoffs improve on the [original two-prime prefix test](https://github.com/eliottcassidy2000/math/blob/8103fb80f6d8f1e75625f3f460f1568c363f8d57/research/collatz-fixed-ascent-83-shortest-two-prime-prefix-vetoes.md), which gives 80 in the first row and 78 in the second. Neither old late prime 82241 nor 139969 is needed. All three preceding-depth witnesses pass all five single-prime gates under consideration as well as the exact dyadic guard. Passing is only local viability. Neither the existing pair nor the overall inverse-length cutoff changes.

## The common gate

Use \(U=5+2\sqrt6\) and \(a_e+b_e\sqrt6=(1+\sqrt6)U^e\). At 127873, \(U^{864}=-1\) and \(U^{432},U^{288}\) have nonzero \(\sqrt6\)-coefficients. Thus 864 is the exact projective order, and \(b_e^2\) can be read on 864 positions instead of on the full norm-group period. It is sufficient to keep just \(e\bmod32\in\{21,24\}\) and \(b_e^2\bmod81\), with no original Pell integrality mark. The mod-81 orbit closes at 54, which divides 864. Keep these residues on the **same** orbit position. The lookup has 21 nonempty keys: 18 read two distinct values and three read six. The two tapes have keys 22 and 67 respectively:

| Tape | Exponent residues mod 864 | Endpoint-expression residues mod 127873 |
|---|---|---|
| First | 280, 469 | 105436, 115766 |
| Second | 85, 760 | 122852, 98478 |

All four endpoint residues are nonzero nonsquares. Replacing mod 81 by mod 27 leaves square-compatible exponents 181 and 568 for the first tape, and 373 and 661 for the second. Keeping mod 81 but reducing the dyadic exponent mark to mod 16 leaves 37 and 712, or 328, respectively. The four-ternary/five-dyadic read is therefore sharp on both tapes for these two nested marks, not across all choices of primes.

## Suffix exactness

In the suffix automaton, a zero updates \(c\mapsto2c\); a one updates \(c\mapsto2c-3^h\) and then increments the odd count \(h\). The first move is the mandatory even inverse. Each leaf uses the existing ternary input pin, the distinct dyadic rungs up to stationarity, and the finite prime gates on the same suffix. The gates may relax other legality, so no local survivor suffices for pruning. A survivor at the previous depth proves sharpness *for this bank*. There are 31 formal slope-eligible suffixes in the first improved cut and 120 formal count-54 suffixes in the second. Each entire suffix family loses.

## Exact replay

```js
function prefixes(rows,fixed){
 const mod=(x,m)=>(x%m+m)%m;
 function inv(a,m){a=mod(a,m);let u=1n,v=0n,b=m;while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v]}if(a!==1n)throw Error("nonunit");return mod(u,m)}
 const p=127873n,J=3n**20n,P=14755320499n,K=92064214136n,R=2944409909n,dt=3n**23n,M=81n,h=54,l=83,D=16n,F=3n**54n*D*P,ca=27n*(2n**83n+3n**54n),A=8n*J*ca;
 const iv=inv(ca/27n,M),iw=inv(8n,M),O=(P*R-K)/J;

 const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const orb=(p,n)=>{let a=1%p,b=1%p,out=[];for(let i=0;i<n;i++){out.push(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p]}return out};
 const bank=[[127873,864,4,false,true],[131071,65536,0,false,true],[51199,1024,0,false,true],[82241,41121,4,true,false],[139969,17496,8,false,true]].map(([p,d,k,old,dyad])=>{
  const m=3**k,l=k?6*3**Math.max(0,k-2):1,X=orb(m,l),Y=orb(p,d),sq=new Uint8Array(p);
  for(let i=0;i<p;i++)sq[i*i%p]=1;
  const g1=gcd(l,d),g2=gcd(d,N),g3=gcd(d,131072),gn=gcd(l,N),gs=gcd(l,131072);
  const X0=Array.from({length:g1},()=>[]);
  for(let i=0;i<X.length;i++)X0[i%g1].push(i);
  const map=new Map();
  for(let e=0;e<d;e++)for(const x of X0[e%g1]){
    if(old&&!E.some(y=>y%g2===e%g2&&y%gn===x%gn))continue;
    if(dyad&&!S.some(y=>y%g3===e%g3&&y%gs===x%gs))continue;
    const v=map.get(X[x])??new Set();v.add(BigInt(Y[e]));map.set(X[x],v);
  }
  return {q:BigInt(p),m:BigInt(m),map,sq};
 });
 function test(c,h){
  const H=3n**BigInt(h),F=H*D*P,ca=27n*(2n**83n+H),A=8n*J*ca,co=c-7n*H,n=ca*R+D*co;if(n%dt)return 0;
  if(!co)throw Error('zero carry');let v=0;for(let z=co;!(z&1n);z>>=1n)v++;let ok=false;
  for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){let t=3*k-4,N=t+3,z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z){ok=true;break}let b=0;while(!(z&1n)){b++;z>>=1n}if(b%2===0&&(z*H&((1n<<BigInt(Math.min(3,N-b)))-1n))===1n){ok=true;break}}
  if(!ok)return 0;
  let mask=0;for(let i=0;i<bank.length;i++){
   const {q,m,map,sq}=bank[i],x=m===1n?0:Number(mod((O-P*(n/dt)*inv(ca/27n,m))*inv(8n,m),m));
   const B=ca*K+D*co*P, v=map.get(x);
   if(v&&[...v].some(y=>sq[Number(mod(F*(A*y+B),q))]))mask|=1<<i;
  }return mask;
 }
 return rows.map(({t:[,,,c,w]})=>{
 const C=[];let z=-14n,s=0;C[1]=[z,s];
 for(let i=1;i<w.length;i++){z*=2n;if(w[i]==="1"){z-=3n**BigInt(s);s++}C[i+1]=[z,s]}
 if(z!==BigInt(c)||s!==h||test(z,54)&1)throw Error("fixture");
 const ans=[];
 for(let k=0;k<=11;k++){
  const n=l-k, out=[];
  function dfs(c,j,i,tail){if((fixed&&(j>h||j+l-i<h))||j+l-i<53)return;if(i===l){out.push([tail,test(c,j),j]);return}
    dfs(2n*c,j,i+1,tail+"0");dfs(2n*c-3n**BigInt(j),j+1,i+1,tail+"1")}
  dfs(...C[n],n,"");ans.push(out);
 }return ans;
 });
}
const rows=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];
const a=prefixes(rows,false),b=prefixes(rows,true);
const result=(z,i,k,m)=>[z[i][k].length,z[i][k].filter(x=>(x[1]&m)===m).map(([w,,h])=>[w,h])];
const Z=[result(a,0,5,5),result(a,0,6,5),result(b,1,10,3),result(b,1,11,3),result(a,1,4,1),result(a,1,5,1)];
if (JSON.stringify(Z)!=="[[31,[]],[57,[[\"001011\",54]]],[120,[]],[330,[[\"10011010111\",54],[\"10011101011\",54],[\"10101101011\",54],[\"10110101011\",54],[\"10111111000\",54],[\"11001101011\",54],[\"11010101011\",54],[\"11011001011\",54],[\"11011111000\",54],[\"11100101011\",54],[\"11101001011\",54],[\"11110001011\",54],[\"11110111000\",54],[\"11111011000\",54],[\"11111101000\",54],[\"11111110000\",54]]],[11,[]],[16,[[\"01011\",53]]]]")throw Error(JSON.stringify(Z));
Z;
```
