# The two length-83 Pell vetoes are exact low-digit gates

The [fixed (32,32) ascent proof](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md) checks a common Pell exponent against a long ternary phase after the tape search. For its last two primes, one can apply the exact same prime veto *without lifting the exponent*: read the tape coefficient once modulo a fixed small power of 3 and once modulo the veto prime. This does not extend inverse length, and does not affect the surviving pair.

Let (x) be the pinned value of (b_e^2), where (a_e+b_e\sqrt6=(1+\sqrt6)(5+2\sqrt6)^e); use the normalization in the [linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). Write (d) for the local norm-group bound, and (t=v_3(d)). Both gates' integrality exponent marks force (e\equiv1\pmod3), since (3\mid\gcd(d,P-1)) and all four integrality marks equal 1 modulo 3. Thus the only eligible ternary branches start at 1 and 4 modulo 6; their (b_e) are units. The group step (U^6=470449+192060\sqrt6) has (v_3(192060)=2). Inductively the coefficient of $\sqrt6$ in (U^{6\cdot3^j}) has valuation (j+2) (cube the element; its scalar term is 1 modulo 3), and the scalar minus one has higher valuation by the norm. A step of (6\cdot3^j) therefore changes (b_e^2) with valuation exactly (j+2) on the two eligible branches: both (a_e,b_e) are units. Each extra (x) digit above modulus 9 fixes one lift of the exponent. In particular (x\bmod3^{t+1}) determines the possible classes (e\bmod 2\cdot3^t). Higher ternary digits can always be matched inside each such eligible class and do not affect compatibility with (d), (P-1), or (2^{17}) (the last two have ternary valuation 1 and 0). This is exact for the linked *single-prime* test when the known ternary precision is at least (t+1); it is not an independence assertion across several primes.

| prime | (t) | needed (x) modulus | nonempty buckets | local exponents per bucket | distinct squared Pell ordinates per bucket |
|---:|---:|---:|---:|---:|---:|
| 82241 | 3 | 81 | 9 | 4 | 2 |
| 139969 | 7 | 6561 | 729 | 2 | 2 |

At length 83 and odd count 54 the two residual inputs use (x=22\pmod{81}) and (x=3307\pmod{6561}), and reproduce the published four and two phases. The last digit is necessary *on the residuals themselves* if you project away that digit while keeping the exact same coefficient modulo (p). At 82241, class (49\bmod81) gives square 64277 for the first residual's coefficient, while class 22 gives only nonsquares. At 139969 class (1120\bmod6561) gives squares 40602 and 1546 for the second residual's coefficient, while class 3307 gives only nonsquares. The reported coarse passes are alias classes, not actual tape or seed witnesses.

## Put the gate before materializing full tapes

For landing 4 and final length (L), write (H=3^h, c_o=c-7H, c_a=27(2^L+H)). In the verifier, the (x) index depends on (c\bmod3^{23+t+1}), via the exact division of (c_a R+16c_o) by (3^{23}). The square test depends only on (c\bmod p) and the two precomputed ordinates at that index. So build this table once, then apply the gate before lifting any full ternary exponent.

There is also an exact prefix filter: if a prefix of length (ell) has coefficient (c_0) and odd count (h_0), a remaining suffix of length (r=L-ell) and odd count (h-h_0) transforms it into (2^r c_0+3^{h_0}C_{mathrm{suffix}}), where (C_{mathrm{suffix}}) is the coefficient computed on that suffix starting at zero. Store the distinct suffix coefficients *jointly* modulo (p3^{23+t+1}), separately by (r,h-h_0). If no such class passes the gate, prune the prefix before generating those tapes. For this relaxation unmatched intermediate integrality, height, and dyadic guards can only remove more suffixes. Do not mix two independently projected suffix sets. No runtime or added depth is claimed for this prefix variant.

## Replay

~~~js

const v_mod=(v,n)=>(v%n+n)%n;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("v_inv");return v_mod(u,m);};
const D=16n,A=27n,R=2944409909n,J=3n**20n,P=14755320499n,K=92064214136n,E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function make(p,d,t){
 let q=3**(t+1), bucket=Array.from({length:q},()=>[]), pairs=E.flatMap(e=>S.filter(s=>(e-s)%2===0).map(s=>[e,s]));
 let D1=g(N,d),D2=g(131072,d), d3=2*3**t, eff=g(d,d3); 
 let orbit=[],a=1,b=1,u=1,v=1;
 for(let e=0;e<d3;e++){orbit.push(v*v%q);[u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];}
 if (u!==1||v!==1)throw Error('3 period');
 // Exponents must agree modulo 2 as well as the public marks. Group by p-phase and enumerate each possible q-phase.
 let by=Array.from({length:eff},()=>[]);
 orbit.forEach((x,e)=>by[e%eff].push(x));
 for(let j=0;j<eff;j++)by[j]=[...new Set(by[j])];
 let phase=0;
 for(let e=0;e<d;e++){
 if(pairs.some(([r,s])=>(e-r)%D1===0&&(e-s)%D2===0)){
   phase++;for(let x of by[e%eff])bucket[x].push([e,b*b%p]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error('p period');
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,d,q,t,bucket,phase,eff,D1,D2,sq};
}
function check(BK,L,h,c){
 let H=3n**BigInt(h), ca=A*(2n**BigInt(L)+H),co=c-7n*H;
 let w=ca*R+D*co; if(w%(A*J))throw Error('unpinned');const q=BigInt(BK.q);
 let z=v_mod(-w/(A*J)*v_inv(ca/A,q),q);
 let x=Number(v_mod(((P*R-K)/J+P*z)*v_inv(8n,q),q)), p=BigInt(BK.p);
 let F=H*D*P,u=Number(v_mod(F*8n*J*ca,p)),v=Number(v_mod(F*(ca*K+D*co*P),p));
 return [x,BK.bucket[x].map(([e,y])=>[e,(u*y+v)%BK.p]),BK.bucket[x].some(([e,y])=>BK.sq[(u*y+v)%BK.p])];
}
for(const [i,args] of [[0,[82241,82242,3]],[1,[139969,139968,7]]]){
 const B=make(...args);
 const constants=[-1013430850948736385620396616n,-329661329354970509162689425n];
 const [x,rows,pass]=check(B,83,54,constants[i]);
 const [passCount,phaseCount]=B.bucket.reduce(([m,n],r)=>[m+!!r.length,n+r.length],[0,0]);
 console.log(B.p,B.q,passCount,phaseCount, x,rows,pass);
 if(pass)throw Error("live");
}
~~~
