# Sharp small square-residue cutoffs on marked Collatz Pell rays

## Length 31: mod 97 is frozen on each ray, not constant across the rays

Take the [length-31 marked Pell census](https://github.com/eliottcassidy2000/math/blob/b7527a2afbaa951a453cc53adc197dae908b094c/research/collatz-step-five-third-square-excluded-through-32.md), with (D=678), stride (T=214990848) of the unit (677+26\sqrt{678}), and marked coordinates (X=2^{16}q, Y=3^8w). The test is whether ((32q^2-85)/113+w^2) is a square. For both norm offsets the norm mod 113 gives (q^2=98), so this expression is integral on the marked rays.

On the eight rays for offset 22086881909, the mod-97 values are (7,28,68,20), twice each (the two signs of a reduced representative). They are genuine constant residues *within* their rays. There is a sharper exact cutoff for each pair of rays:

| Reduced representative ((X,|Y|)) | Smallest cutoff M | Frozen value modulo M |
|---|---:|---:|
| (298844, 8159) | 71 | 33 |
| (362884, 11361) | 31 | 3 |
| (640864, 23251) | 7 | 3 |
| (3150820, 120737) | 7 | 3 |
| (214628, 161), other offset | 5 | 2 |

Here cutoff M means applying *all square-residue tests for moduli at most M on the same exponent*. Each displayed modulus alone is an obstruction for its paired rays: the stride is the identity and the value is a frozen nonsquare. Sharpness requires more than checking every smaller modulus separately. The replay gives one common exponent on each ray passing every test below M. It is enough to check prime powers since being a square residue modulo a composite is equivalent to passing at all its coprime primary factors.

## Reciprocal controls: sharp cutoff 61 versus 89

This pushes [Lagrange's through-24 controls](https://github.com/eliottcassidy2000/math/blob/c0c0a437f974550c91072d021be5ab65f0122bb6/research/collatz-normalized-six-phase-and-small-modulus-controls.md). For the square-drop/raw-chord pair of rays, modulus 61 remains sharp, now even against the joint bank of every modulus below it. For the reciprocal square-drop/rival-sum pair, **89 is sharp** in place of the earlier modulus-239 pair. At that cap four prime-power tests are necessary and sufficient. The simplest set is ({3,11,41,89}):

* The 11 and 41 conditions leave (h=3) or (h=1mod 5) on the first and second ray, respectively.
* Modulo 3 both need (h=1mod3). The synchronized phases are therefore 13 and 1 mod 15.
* Modulo 89 the two allowed sets mod 15 are ({1,4,6,8,11}) and ({3,6,8,10,13}); each misses its named synchronized phase.

The replay checks that every triple of prime-power tests with cap 89 leaves a phase. This is a count of prime-power probes, not a count of composite moduli that can package multiple probes. All these statements concern the cited Pell rays, not other rival words or full Collatz descent.

## Exact replay: length 31

```js

const D=678n, e=[677n,26n], t=214990848n,U=65536n,V=6561n;
const mod=(x,p)=>(x%p+p)%p;
function mul([x,y],[a,b],m){return [mod(x*a+D*y*b,m),mod(x*b+y*a,m)]}
function pow(x,k,m){let a=[1n,0n];for(;k;k>>=1n){if(k&1n)a=mul(a,x,m);x=mul(x,x,m)}return a}
function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y]}
function row(r,h,m){
 const p=BigInt(m),M=U*V*p,F=pow(e,t,M),s=mul(r,pow(e,h,M),M);
 const sq=new Set(Array.from({length:m},(_,i)=>BigInt(i*i%m))),A=[];
 const inv=mod(eg(113n,p)[1],p);
 let W=s;
 do{const [x,y]=W;if(x%U||y%V)throw Error("marks");const q=x/U,w=y/V;A.push(+sq.has(mod((32n*q*q-85n)*inv+w*w,p)));W=mul(W,F,M);}while(W[0]!==s[0]||W[1]!==s[1]);
 let k=1;while(k<A.length&&(A.length%k||A.some((v,i)=>v!==A[i%k])))k++;
 return [m,k,A.slice(0,k).flatMap((v,i)=>v?[i]:[])];
}
function PP(L){let out=[];for(let p=2;p<=L;p++){let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break}if(ok)for(let q=p;q<=L;q*=p)out.push(q)}return out.sort((a,b)=>a-b)}

const cases=[[[298844,8159],85943717,71,7,152832669],[[298844,-8159],129047131,71,7,123127940],[[362884,11361],15498813,31,28,108],[[362884,-11361],199492035,31,28,116],[[640864,23251],91478888,7,68,0],[[640864,-23251],123511960,7,68,1],[[3150820,120737],22069429,7,20,1],[[3150820,-120737],192921419,7,20,0],[[214628,161],185840597,5,2,1],[[214628,-161],29150251,5,2,0]];
for(const [r0,h0,p,v97,j] of cases){
 const r=r0.map(BigInt),h=BigInt(h0);
 function evalp(m){let Q=BigInt(m);
  if(pow(e,t,Q).join()!=="1,0")throw Error("not frozen");
  const [x,y]=mul(r,pow(e,h,Q),Q),q=mod(x*eg(U,Q)[1],Q),w=mod(y*eg(V,Q)[1],Q);
  return Number(mod((32n*q*q-85n)*eg(113n,Q)[1]+w*w,Q));
 }
 let a=evalp(p);
 if(a!==({71:33,31:3,7:3,5:2})[p]||evalp(p===5?5:97)!==v97||row(r,h,p)[2].length)throw Error("residue");
 for(const m of PP(p-1)){const [_,d,A]=row(r,h,m);if(!A.includes(j%d))throw Error("small wheel witness");}
}

```

## Exact replay: reciprocal controls

```js
const md=(x,m)=>(x%m+m)%m;
const pows=(e,k,D)=>{let a=1n,b=0n;for(let i=0;i<k;i++)[a,b]=[e[0]*a+D*e[1]*b,e[1]*a+e[0]*b];return [a,b]};
const DS=[290n,59n],E=[pows([579n,34n],6,290n),pows([530n,69n],6,59n)];
const SS=[[[98080023079498n,5759457268275n],[4634258n,272133n]],[[7686054n,1000639n],[1061200108674n,138156486481n]]];
function bank(t,i,m){
 const p=BigInt(m),M=(t===0?4698n:81n)*p,D=DS[t],u=E[t][0]%M,v=E[t][1]%M;
 let [a,b]=SS[t][i].map(q=>q%M),a0=a,b0=b,sq=new Set(Array.from({length:m},(_,j)=>BigInt(j*j%m))),A=[];
 do{let d=t===0?a/58n:b,n=t===0?4n*(59n*d*d-23n):290n*d*d-65n;if((t===0&&a%58n)||n%81n)throw Error("division");
 A.push(+sq.has(md(n/81n,p)));[a,b]=[(u*a+D*v*b)%M,(v*a+u*b)%M];
 }while(a!==a0||b!==b0);
 let j=1;while(j<A.length&&(A.length%j||A.some((v,i)=>v!==A[i%j])))j++;
 return [m,j,A.slice(0,j).flatMap((x,i)=>x?[i]:[])];
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
const H=[11199548976n,2837636776n,1501921095073n,111673224916n];
function primePowers(L){
 const out=[];for(let p=2;p<=L;p++){let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break}if(ok)for(let q=p;q<=L;q*=p)out.push(q)}
 return out.sort((a,b)=>a-b);
}
function fit(rows){
 const C=rows.slice().sort((a,b)=>a[2].length-b[2].length),h=[];
 function go(i){if(i===C.length)return true;const [,p,A]=C[i];
  for(const a of A)if(h.every((b,j)=>(a-b)%gcd(p,C[j][1])===0)){h.push(a);if(go(i+1))return true;h.pop()}
  return false;
 }return go(0);
}
const expected=[
 [[3,3,[1]],[11,5,[1,3]],[41,5,[0,2,3,4]],[89,15,[1,4,6,8,11]]],
 [[3,3,[1]],[11,5,[1,3]],[41,5,[0,1,2,4]],[89,15,[3,6,8,10,13]]]
];
for(let i=0;i<4;i++){
 const L=i<2?61:89,t=i>>1,j=i%2;
 const rows=primePowers(L).map(m=>bank(t,j,m));
 if(rows.some(([m,d,A])=>m<L&&!A.includes(Number(H[i]%BigInt(d)))))throw Error("smaller cutoff witness");
 if(i<2){if(rows.find(x=>x[0]===61)[2].length)throw Error("frozen veto");continue;}
 if(JSON.stringify([3,11,41,89].map(m=>rows.find(x=>x[0]===m)))!==JSON.stringify(expected[j])||fit(expected[j]))throw Error("short veto");
 const active=rows.filter(x=>x[1]!==x[2].length);const W=[];
 for(let a=0;a<active.length;a++)for(let b=a+1;b<active.length;b++)for(let c=b+1;c<active.length;c++)
   if(!fit([active[a],active[b],active[c]]))throw Error("triple veto");
 for(let a=0;a<active.length;a++)for(let b=a+1;b<active.length;b++)for(let c=b+1;c<active.length;c++)for(let d=c+1;d<active.length;d++){
   const C=[active[a],active[b],active[c],active[d]];
   if(!fit(C))W.push(C.map(x=>x[0]));
 }
 if(JSON.stringify(W)!=="[[3,11,41,89],[9,11,41,89],[11,27,41,89],[11,41,71,89],[11,41,81,89]]")throw Error("four-bank census");
}

```
