# Centered gcd screens share a Pascal-run pass

This combines the [centered endpoint toll](https://github.com/eliottcassidy2000/math/blob/main/research/hardy_gilbreath_centered_endpoint_tolls_and_height_four_20261214.md) and the [shared uncentered gcd screen](https://github.com/eliottcassidy2000/math/blob/02f18a3ae2cafc2d4c1cc8d00b938e89d25d2cd2/research/gilbreath_shared_gcd_pascal_run_screen_20261215.md). The centered screen never widens a parent interval, but keeps the same O(N(1+runs_1(t))) shared-pass complexity at a fixed depth t≥1, in word operations apart from gcd and word-width costs.

**Proof.** For a top window z_i,…,z_(i+t), let G be the gcd of the t absolute adjacent differences and R=max(z)−min(z). If G=0 the apex is zero. Otherwise all values have the same residue mod G. Subtract the minimum, divide by G, and perform the fold on that nonnegative tape. Translation disappears after the first step and positive scaling commutes with absolute difference. Thus the actual apex A is a multiple of G in [0,R]. Its normalized parity is the XOR of the normalized leaf bits at the submasks j⊆t. Put u=v₂(G). Each selected leaf at its u-th raw bit differs from the normalized bit by the same XOR offset (the u-th bit of the subtracted minimum), because z minus the minimum is divisible by 2^u. There are an even number of selected sites for every t≥1, so the common offset cancels. Hence the allowed set is precisely the screen
```
A ∈ [0,R],    A/G ≡ bit_u( XOR_(j⊆t) z_(i+j) ) mod 2.
```
Here “precisely” describes the constraint, not that every candidate value is attained. This is the four-vertex XOR chart applied to two equal-offset flags; G is still local to each window. The uncentered gcd g divides G and R≤max(z). If v₂(G)=v₂(g), normalized parity agrees since G/g is odd; otherwise all allowed A are 0 on the g-layer, where the raw XOR is also 0. Thus even the centered candidate set, not just its hull, is nested inside the old one.

**All shifts.** Compute G from a sliding gcd of the adjacent-difference tape; compute R from sliding min and max. Then compute the word-valued submask XOR on the *original* tape, one sliding pass per maximal run of ones of t. A run of b ones beginning at bit a gives a window of length 2^b on each residue lane modulo 2^a; add and remove by XOR. The different runs have disjoint digit support, so every submask occurs once. Select the local bit only at the end. No shared gcd is imposed on neighboring windows.

**Prime replay.** On the consecutive odd prime half-gap tape below 100,000, depths 2–48 give 449,555 screens. The upper bound falls in 245,365, the lower bound rises in 2,763, and 2,752 formerly undecided cells become provably ≤1. For 2,003 neighboring parent pairs the centered intervals alone also certify that their absolute difference is ≤1 when the uncentered intervals could not. Example at parent depth 5: primes (7,11,13,17,19,23,29,31) give the pair [0,2],[1,3] without centering, and [0,2],[1,1] with it, certifying the merged cell. This still leaves unresolved windows; it is not a proof at the infinite wall.

## Standalone replay
~~~js
const lim=100000,a=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!a[p])for(let j=p*p;j<lim;j+=p)a[j]=1;let p=[];for(let j=3;j<lim;j+=2)if(!a[j])p.push(j);let z=p.slice(1).map((v,i)=>(v-p[i])/2);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return Math.abs(a)}, bits=n=>{let j=n,L=[];for(;;){L.push(j);if(!j)return L;j=(j-1)&n;}}, v2=g=>{let u=0;while(!(g&1)){u++;g/=2}return u}, screen=(g,H,x)=>{if(!g)return [0,0];let b=(x>>v2(g))&1,k=Math.floor(H/g);return [g*b,g*(k-(k-b)%2)]};let row=z.slice(), total=0, str=0, low=0, only=0, gates=0,w,wf;
function runXor(z,t){
 let v=z.slice();for(let a=0,words=t;words>0;){if(!(words&1)){words>>=1;a++;continue;}let first=a;while(words&1){words>>=1;a++}let step=2**first,len=2**(a-first),span=(len-1)*step,c=new Int32Array(v.length-span);
 for(let r=0;r<Math.min(step,c.length);r++){let acc=0;for(let j=r;j<=r+span;j+=step)acc^=v[j];for(let i=r;i<c.length;i+=step){c[i]=acc;if(i+step<c.length)acc^=v[i]^v[i+len*step];}}
 v=c;
 }return v;
}
for(let t=1;t<=48;t++){let J=bits(t),X=runXor(z,t);row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));let prevS, prevC;
for(let i=0;i<row.length;i++){let g=0,h=0,m=1e9,G=0,x=0;
for(let j=0;j<=t;j++){let v=z[i+j];g=gcd(g,v);G=gcd(G,v-z[i]);m=Math.min(m,v);h=Math.max(h,v);}
for(let j of J)x^=z[i+j];if(x!==X[i])throw Error('run');
let S=screen(g,h,x),C=screen(G,h-m,x);if(row[i]<C[0]||row[i]>C[1]||row[i]% (G||1)||C[0]<S[0]||C[1]>S[1])throw Error(i);if(t>=2){if(C[1]<S[1]){str++;if(!w)w={t,i,p:p.slice(i,i+t+2),g,G,x,S,C,actual:row[i]}}if(C[0]>S[0])low++;if(C[1]<=1&&S[1]>1)only++;
if(prevS){let cap=(A,B)=>Math.max(A[1]-B[0],B[1]-A[0]);if(cap(prevC,C)<=1&&cap(prevS,S)>1){gates++;if(!wf&&t>=5)wf={t,i:i-1,p:p.slice(i-1,i+t+2),prevS,S,prevC,C};}}total++;}prevS=S;prevC=C;}}
console.log({total,str,low,only,gates,w,wf});
~~~
