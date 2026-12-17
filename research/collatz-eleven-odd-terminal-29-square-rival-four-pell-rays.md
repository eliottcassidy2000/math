# Four exact Pell rays for the eleven-odd terminal square-rival join

Littlewood's [sharp 29-step result](https://github.com/eliottcassidy2000/math/blob/c1be31b0525efedf46f660ece1373c334fffbbec/research/collatz-eleven-odd-terminal-square-chord-sharp-29-square-rival.md) answers existence in Ramanujan's eleven-odd, six-halving chord family. An independent reverse audit [in the replay below] runs through length 29. The following classifies **all** its shortest square-rival lifts: four Pell rays, each with one phase modulo **442368**.

## Four rays, one mark on each

Write P=308219 and positive even q≡±24502 mod P. The original seed and chord landing are
```
n=(131072q²−175099)/P,   y=(177147q²+175099)/P.
```
The length-29 word, read backwards, is 10010001101101101101111111101 (1 odd, 0 even). Its two square conditions give
```
X²−616438Y²=7543928026,   X=32768q, Y=81m,
```
where m² is the rival. Thus X≡0 mod 65536, Y≡81 mod 162, and X≡±32768·24502 mod P. Let ε=a+b√616438 be the least positive norm-one unit greater than one (continued-fraction convergent 818, counting the first convergent as 1). To specify the reduced representatives compactly, the table gives r=X/Y mod 7543928026 and the **zero-based** convergent index of (√616438−r)/7543928026, followed by the allowed unit exponent mod 442368:

```
r           CF index    exponent
6078404106      699      417181
4946845490      571      286778
2597082536      259      155589
1465523920      133       25186
```

In the norm equation, C=7543928026=2·1181·3193873 is squarefree, so gcd(X,Y)=1 and Y is invertible modulo C. The square roots of D=616438 modulo C give exactly the four r values. Reduce a positive solution X+Y√D into [√C, ε√C); then X>0, Y≥0. The case Y=0 would require C square. Writing X=rY+Ck gives
```
| k/Y − (√D−r)/C | = 1/(Y(X+Y√D)) < 1/(2Y²).
```
The reduced rational k/Y is therefore a convergent. Checking until Y>a(⌊√C⌋+1), a strict upper bound for the reduced Y, gives just the four table representatives. They all belong to the reduction interval (their X have at most 377 digits, while ε has more than 450), so these are distinct rays.

On each representative, the unit-clock period modulo 65536 is 16384 and there is a unique index with X=0 and Y odd there. Modulo 81 the period is 54 and there are two hits, separated by 27, with Y=0. Parity selects one of these; CRT then gives the stated period. Mod P, a≡−1 while D≡0, so the required set ±32768·24502 is preserved at every step. The phase conditions give actual integer reverse paths; an odd denominator cannot be introduced and then removed by a subsequent inverse, so integrality of the last address implies all intermediate addresses are integral, with the indicated parities. The smaller-source inequality holds from the affine formula. With four disjoint rays and n growing as ε^(2j), the count of larger seeds at most B is log(B)/(221184 log ε)+O(1). This is not a bound for arbitrary Collatz seeds.

## Independent reverse audit

The prefix search keeps the shared q address and filters integrality at powers of 3, odd square mod 8, and the exact affine height. No word survives these necessary conditions through 27. At 28 the sole norm is X²−924657Y²=1324252879. The prime 2593 divides the right side exactly once and is inert, so the norm is impossible. At 29 the sole remaining word is the one above. All of this excludes whole chord-root classes, not just a finite seed range.

```js
const mod=(x,m)=>(x%m+m)%m; const P=308219n,A0=177147n,B0=175099n,lo=24502n**2n;function sq3(z,m){if(!z)return true;let s=0;while(z%3n===0n){z/=3n;s++;}return s%2===0&&z%3n===1n;}
function inv(z,m){let a=z,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('inverse');return mod(u,m);}

let sp=new Uint8Array(100001);let pp=[];for(let p=2;p<=100000;p++)if(!sp[p]){pp.push(BigInt(p));if(p*p<=100000)for(let j=p*p;j<=100000;j+=p)sp[j]=1;}
function leg(a,e,m){let x=mod(a,m),y=1n;for(;e;e>>=1n,x=x*x%m)if(e&1n)y=y*x%m;return y;}
function inert(L,k,B){
 const f=L%2?6n:3n, D=k%2?f*P/3n:f*P;
 let z=B<0n?-f*B:f*B; if(!z)return 0n;
 for(const p of pp){if(p*p>z)break;if(z%p)continue;let v=0;do{v++;z/=p;}while(z%p===0n);if(v%2&&leg(D,(p-1n)/2n,p)===p-1n&&p>2n)return p;}
 if(z>2n&&z<10000000000n&&leg(D,(z-1n)/2n,z)===z-1n)return z;return 0n;
}

function optimized(H){
 let R=[[A0,B0,P,'',0]],out=[];
 for(let L=1;L<=H;L++){let S=[],hit=[],t=0;for(let[A,B,D,w,s] of R)for(let b=L===1?1:0;b<2;b++){
 const a=2n*A,c=2n*B-(b?D:0n),d=D*(b?3n:1n),v=w+b,k=s+b,g0=3n**BigInt(Math.min(11,k));
 if(c%g0)continue;
 if(k>11){const M=3n**BigInt(k-11);if(!sq3(mod(-(c/g0)*inv(a/g0,M),M),M))continue;}
 S.push([a,c,d,v,k]);if(!b)continue;
 const g=P*a-131072n*d,j=P*c+175099n*d;if(g>=0n&&g*lo+j>=0n)continue;
 if(mod(c,8n)!==d%8n)continue;
 t++;const pp=inert(L,k,c);if(!pp)hit.push([v,String(a),String(c),String(d),k]);
 }out.push([L,S.length,t,hit]);if(hit.length||S.length>1000000)return out;R=S;}
 return out;
}
const Aaudit=optimized(29);
if(Aaudit.length!==29||Aaudit.slice(0,27).some(z=>z[2])||Aaudit[27][2]!==1||Aaudit[27][3].length||String(Aaudit[28][3].map(z=>z[0]))!=='10010001101101101101111111101')throw Error('reverse cutoff');
function isqrt(n){if(n<0n)return -1n;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function unit(D){const a0=isqrt(D);if(a0*a0===D)return null;let m=0n,d=1n,a=a0,x0=0n,x=1n,y0=1n,y=0n;for(let k=1;k<=10000;k++){[x0,x]=[x,x*a+x0];[y0,y]=[y,y*a+y0];if(x*x-D*y*y===1n)return[x,y,k];m=d*a-m;d=(D-m*m)/d;a=(a0+m)/d;}return null;}
const C=7543928026n,D=616438n,[A,B]=unit(D),cap=A*(isqrt(C)+1n);
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('inv');return mod(u,m);}
const fs=[2n,1181n,3193873n],roots=fs.map(p=>{let a=[],N=Number(p),d=Number(D%p);for(let i=0;i<N;i++)if(i*i%N===d)a.push(BigInt(i));return a;});
const rs=[];for(const a of roots[0])for(const b of roots[1])for(const c of roots[2])rs.push(mod([a,b,c].reduce((s,r,i)=>{let m=C/fs[i];return s+r*m*inv(m%fs[i],fs[i]);},0n),C));
const floor=(x,y)=>{let q=x/y;return y*q===x||((x<0n)===(y<0n))?q:q-1n;};
function reps(r){let P=-r,Q=C,k0=0n,k1=1n,y0=1n,y1=0n,ans=[];const s=isqrt(D);
 for(let i=0;i<10000;i++){let a=floor(s+P,Q);if(Q<0n&&(s+P)%Q===0n)a--;
 [k0,k1]=[k1,a*k1+k0];[y0,y1]=[y1,a*y1+y0];if(y1>cap)return ans;
 let x=r*y1+C*k1;if(y1>0n&&x>0n&&x*x-D*y1*y1===C)ans.push([x,y1,r,i]);
 P=a*Q-P;Q=(D-P*P)/Q;
 }throw Error('CF');}
function step(x,y,m){return [mod(A*x+D*B*y,m),mod(B*x+A*y,m)];}
function clock(x,y,m,pass){let u=mod(x,m),v=mod(y,m),i=0,h=[];const p=u,q=v;do{if(pass(u,v))h.push(i);[u,v]=step(u,v,m);i++;if(i>3000000)throw Error('clock');}while(u!==p||v!==q);return [i,h];}
const gcd=(a,b)=>b?gcd(b,a%b):a;

const out=[];
for(const [x,y,r,index] of rs.flatMap(reps)){
 const h=clock(x,y,65536n,(a,b)=>!a&&b%2n===1n),k=clock(x,y,81n,(a,b)=>!b);
 const P=308219n,q0=mod(32768n*24502n,P);
 if(h[0]!==16384||k[0]!==54||h[1].length!==1||k[1].length!==2||A%P!==P-1n||![q0,P-q0].includes(x%P))throw Error('separate clocks');
 let j=h[1][0];while(!k[1].includes(j%54))j+=16384;
 if(j>=442368)throw Error('CRT');
 out.push([String(r),index,j,x.toString().length,y.toString().length]);
}
if(JSON.stringify(out)!==JSON.stringify([["6078404106",699,417181,377,374],["4946845490",571,286778,315,312],["2597082536",259,155589,149,146],["1465523920",133,25186,87,84]]))throw Error('orbits');

```
