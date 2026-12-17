# Fixed-prefix repairs of the first shared joins cannot give two square rivals through 82

Take the six [sharp 71/75 shared ordinary fresh-join word pairs](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md). In each word keep everything *before its final run of O's*, where O is the odd inverse, then allow that whole terminal run to be rewritten or extended. Keep the original shared ternary cylinder (refinements allowed). Neither the two 5/13 cylinders on the marked depth-64 no-111 ray nor the four 12/13 cylinders on the marked one-triple ray has a pair of positive smaller square rivals **in this repair family through cap 82**. There are 985 compatible candidate pairs after the exact terminal dyadic and height tests. The subsequent same-orbit prime screen kills all 985. This is a restriction on the named prefixes, not an exclusion for arbitrary words on those seed cylinders. It is different from [extending the original words without changing any moves](https://github.com/eliottcassidy2000/math/blob/90b505bf80d8f515a806b03fc23de5a07063308b/research/hardy-collatz-71-shared-join-square-source-extensions-through-15.md).

| Pair | Original ternary representative v | First possible common cap with 2-adically square rivals | Compatible pairs through 82 | Remaining on the marked ray |
|---|---:|---:|---:|---:|
| 5/13 | 693064755647 | 79 | 260 | 0 |
| 5/13 | 7208444259323 | 73 | 485 | 0 |
| 12/13 | 1525968851543 | 78 | 60 | 0 |
| 12/13 | 2223648235511 | 78 | 60 | 0 |
| 12/13 | 486557943308 | 78 | 60 | 0 |
| 12/13 | 1533077019260 | 78 | 60 | 0 |

The four 12/13 rows all have individual minimum repaired lengths 78 and 76. Those two shortest repairs never share the same ternary address. Moving the landing-13 repair to 77 gives exactly one compatible pair at cap 78 in each row. They fail respectively at moduli 11,11,11,7 in the listed order. The 5/13 cap-73 pair gives endpoint residues (8,0) modulo 13 on both dyadic subrays; 8 is a nonsquare. It would be possible to retain the same forward word and both ordinary joins at 73 if one asked only for 2-adic endpoint squares, so the odd-prime screen matters.

## Exact first-stage reduction

The shortcut inverse maps are E(y)=2y and O(y)=(2y−1)/3 on the legal class y≡2 mod 3. After stripping terminal pairs of E (multiplications by 4), any square endpoint of a shortest repair is odd: a single unpaired terminal E after an odd endpoint gives valuation one. The odd endpoint is a square in Z_2 iff the last three letters are OEO. Indeed O(O(y))+1=(2/3)^2(y+1), yielding 3 or 7 mod 8; EEO gives 5; an input to EO produced by O is odd, yielding 1. The tails being replaced are long enough that all repairs under consideration retain the first inverse and its freshness. Any stripped valid repair would still retain the same fixed prefix: even before the OEO constraint, the slope requires at least the length of the old final O-run.

Write x=x0+S v and retain the original v residue. Carry both affine maps together: x=x0'+Xh and endpoint y=y0+Ah. An O may force one new base-three digit; restrict both maps with that same digit. For large positive lifts a positive smaller endpoint requires A<X. Equality cannot occur for these lengths, since its slope relative to x is 2^(reverse length−landing index) times a power of 3. With t moves left, the smallest slope multiplier is (2/3)^t; with OEO required at the end it pays an additional factor 3. Intersect terminal cylinders by comparing the finer residue with the coarser modulus. This preserves the same seed for the two endpoint checks. We use the asymptotic smaller-source gate, as in the named original marked families. No claim is made for a finite low outlier outside that gate.

## Same-exponent prime screen

Use the [integral chord representatives](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md) and the [full ternary marks](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md). Let Hodd be the odd part of the published full period. At the odd primes of the marking modulus, powers of the old unit through Hodd are ±1 (each local order has at most one factor 2); all required unsigned congruences therefore persist. Squaring absorbs the sign at 3; each surviving step has the same exact ternary isometry. For 5/13 odd exponent differences lose the branch. On the even branch Y is divisible by 4 and the short stride gives exact difference valuation 2+v2(index difference) for Y. The only no-111 corridor disk has v2(Y)=4, corresponding to shifts 0 and 16 modulo 32 in Hodd units; check both. For 12/13 it is safe to test the whole Hodd power family before requiring any later dyadic word. Each ternary mark pins one exponent class modulo the indicated power of 3. Sweep the full period of that mark at each tested odd prime, and reject only when *no exponent residue* makes both endpoint residues square. A prime dividing the seed formula denominator is omitted. The replay uses only the first veto per case; among the six tables the largest first-veto prime is 31.

Three methods carried over from unrelated archive topics: [finite connector menus](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/terminal-connector-menus-vs-local-fault-count.md) for replacing the smallest terminal part of a witness; [quadratic-read rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md) for separating a decision bit from the phase it observes; and [cyclic-13 frieze precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-thirteen-frieze-first-digit-rank-and-smith.md) for catching an exact local obstruction without adding meaningless precision to every chart.

## Replay

```js
const records=(()=>{
function normOne(D,M){
 let A=0n;while((A+1n)*(A+1n)<=D)A++;
 let m=0n,d=1n,a=A,C=[];
 do{m=d*a-m;d=(D-m*m)/d;a=(A+m)/d;C.push(a)}while(a!==2n*A);
 const L=C.length,N=L*(L&1?2:1);
 let p=1n,r=0n,q=0n,s=1n;
 for(let k=0;k<N;k++){const u=k===0?A:C[(k-1)%L];[p,r]=[(u*p+r)%M,p];[q,s]=[(u*q+s)%M,q];}
 return {L,U:[p,q]};
}
function mul(D,[a,b],[c,d],M){return [(a*c+D*b*d)%M,(a*d+b*c)%M]}
function power(D,a,k,M){let b=[1n,0n];while(k){if(k&1n)b=mul(D,b,a,M);a=mul(D,a,a,M);k>>=1n;}return b}
function val(x,p){if(x===0n)return "≥cap";let k=0;while(x%p===0n){x/=p;k++;}return k;}


const certs=[
["5,13",5,113n,85n,203925n,21257640n,[18008697289626458961461397250n,50734763773610780517650785n]],
["12,13",12,10657n,13349n,1068347n,2657205n,[45991060386863781512450716977387766531572181309216776207189169907525956747788357664143593316656017140481071148038850n,9434165888624350955170217413382745570217630487843381141690389894308537629217100720263346519278448945597607631815n]]
];

const A=[[5,125995n,-2281206375n,113n,85n,32n,80n,15290200741155840000000n],[12,23765110n,-669167250n,10657n,13349n,4096n,5n,90125923284567360000000n]],M=2n**100n,X0=1019n+512n*3n**14n*12n, S=8192n*3n**14n;
const md=(x,m)=>(x%m+m)%m, inv=(a,m)=>{let z=0n,w=1n;for(let b=m;a;){let q=b/a;[b,a]=[a,b%a];[z,w]=[w,z-q*w];}return md(z,m);};
function row(k){const [i,D,N,a,b,t,s,H]=A[k],[name,,a0,b0,e,,P]=certs[k],u=normOne(D,M).U;
 const root=mul(D,P,power(D,u,e,M),M);
 const B=(w)=>md((t*w*inv(27875n**2n,M)-b)*inv(a,M),M);
 const x0=B(root[0]**2n);
 return {i,D,N,a,b,t,s,H,Odd:H>>BigInt(val(H,2n)),e,P,u,root,x0,B};}
function forward(x,k){
 let w="",O=1n,T=1n;
 for(let i=0;i<k;i++){
  const b=x&1n;w+=String(b);T*=2n;if(b){O*=3n;x=(3n*x+1n)/2n;}else x/=2n;
  if(w.endsWith("111")||O<=T)return {ok:false,j:i+1,w};
 }
 return {ok:true,w};
}
function extend(x,k,L){
 const t=forward(x,k);if(!t.ok)return null;if(k===L)return [x,t.w];
 for(const b of [1n,0n]){const a=extend(x+(b<<BigInt(k)),k+1,L);if(a)return a;}return null;
}
const W=[[5,"693064755647","22876792454961",71,65,"00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],[5,"7208444259323","22876792454961",71,70,"00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"],[12,"1525968851543","2541865828329",75,70,"000000101110010101011101100100110111110011011011110001110111101111111111111","0000100011110100100110111101000011111010101011111111111111001101111111"],[12,"2223648235511","2541865828329",75,70,"000000101110010101011101100100110111110011011011110111110110110110111111111","0000100011110100100110111101000011111010101011111111010111111111110111"],[12,"486557943308","2541865828329",75,70,"001001000110101001101101010101011001110110111101111000111011110111111111111","0000100011110100100110111101000011111010101011111111111111100110111111"],[12,"1533077019260","2541865828329",75,70,"001001000110101001101101010101011001110110111101111011111011011011011111111","0000100011110100100110111101000011111010101011111111101011111111111011"]];

function menus(W,all=false,max=82){
 const mod=(a,m)=>(a%m+m)%m;
 function check([j,v0,P0,l,k,w,t],col){
  const v=BigInt(v0),p=BigInt(P0),s=8192n*3n**14n,x0=1019n+512n*3n**14n*12n;
  const d=col?13:j, word=col?t:w, r=word.match(/1+$/)[0].length;
  const xs=x0+s*v, X=s*p;
  let y=xs,A=X;
  for(let i=0;i<d;i++){if(A%2n)throw Error("forward affine");if(y%2n){y=(3n*y+1n)/2n;A=3n*A/2n;}else{y/=2n;A/=2n;}}
  for(const c of word.slice(0,-r)){if(c==="0"){y*=2n;A*=2n;}else{if(y%3n!==2n||A%3n)throw Error("known legal");y=(2n*y-1n)/3n;A=2n*A/3n;}}
  const out=[];
  function floor(z0,zm){for(let h=0;h<=30;h++)if(z0*2n**BigInt(h)<zm*3n**BigInt(h))return h;throw 0;}
  const r0=floor(A,X),lb0=floor(3n*A,X);
  if(r0!==r)throw Error("known r");
  let n=0;
  function visit(y,A,x,X,n0,b,B,word){
   if(!n0){
    if(/* shortest odd square, with paired terminal halvings stripped */!word.endsWith("101")||A>=X||mod(y,8n)!==1n)return;
    if(y<=0n||A%8n!==0n)throw Error("positive or local precision");
    out.push([word,String(b),String(B),String(y%8n)]);return;
   }
   if(A*2n**BigInt(n0)>=X*3n**BigInt(n0))return;
   // The final three moves of an odd square continuation are OEO.
   if(n0>=4||n0===2)visit(y*2n,A*2n,x,X,n0-1,b,B,word+"0");
   if(n0===2)return;
   let d=0n;
   if(A%3n===0n){if(y%3n!==2n)return;visit((2n*y-1n)/3n,2n*A/3n,x,X,n0-1,b,B,word+"1");return;}
   while((y+A*d)%3n!==2n)d++;
   visit((2n*(y+A*d)-1n)/3n,2n*A,x+X*d,X*3n,n0-1,b+B*d,B*3n,word+"1");
  }
  for(n=lb0;n<=Math.min(r+27,max-word.length+r);n++){visit(y,A,xs,X,n,v,p,"");if(out.length&&!all)break;}
  return {i:j,d,v:v0,r,lb:lb0,total:out.length?word.length-r+n:null,extra:n-r,menus:out};
 }
 return W.flatMap(w=>[check(w,0),check(w,1)]);
}

function seed(r,k,p){
 const key=[r.D,p].join(),u=P3Cache.get(key)??normOne(r.D,p).U;P3Cache.set(key,u);const [X,Y]=mul(r.D,r.P,power(r.D,u,r.e+r.Odd*k,p),p);
 return [md((r.t*X*X*inv(27875n**2n,p)-r.b)*inv(r.a,p),p),X,Y];
}
function digitLift(f,p,s,n,x){
 let k=0n,h=1n,m=p**BigInt(s);
 if(md(f(k,m)-x,m))throw Error("base");
 for(let j=0;j<n;j++){m*=p;const q=[];for(let d=0n;d<p;d++)if(!md(f(k+h*d,m)-x,m))q.push(d);
 if(q.length!==1)throw Error("local digit");k+=h*q[0];h*=p;}
 return [k,h];
}

const R=menus(W,true,82),out=[],pr=[7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n];
function ep(y,w,p){const i=inv(3n,p);for(const b of w)y=md(b==="1"?(2n*y-1n)*i:2n*y,p);return y;}
function forwardPair(x,p,j){let y=x,X=X0,a=[];const i=inv(2n,p);for(let d=1;d<=13;d++){if(X&1n){X=(3n*X+1n)/2n;y=md((3n*y+1n)*i,p);}else{X/=2n;y=y*i%p;}if(d===j||d===13)a.push(y);}return a;}
const UCache=new Map(),P3Cache=new Map();
function merge(Q,A,B,rows){
 const r=row(Q[0]===5?0:1),step=Q[0]===5?32n:1n,offs=Q[0]===5?[0n,16n]:[0n],first=[];
 for(const offset of offs){
  const F=(t,p)=>seed(r,offset+step*t,p)[0], k=String(rows[3]).length;
  let j=0;for(let m=rows[3];m>1n;m/=3n)j++;
  const [t3,h3]=digitLift(F,3n,14,j,X0+S*rows[2]);
  const c=(r.e+r.Odd*(offset+step*t3)),h=r.Odd*step*h3;
  let veto="";
  for(const p of pr){
   if(27875n%p===0n||r.a%p===0n)continue;
   const key=[r.D,p].join(),u=UCache.get(key)??normOne(r.D,p).U;UCache.set(key,u);
   const z=mul(r.D,r.P,power(r.D,u,c,p),p),g=power(r.D,u,h,p);
   const sq=new Set(Array.from({length:Number(p)},(_,i)=>String(BigInt(i)**2n%p)));
   let Z=z,n=0,yes=false,values=[];
   do{let x=md((r.t*Z[0]*Z[0]*inv(27875n**2n,p)-r.b)*inv(r.a,p),p);
    const [a,b]=forwardPair(x,p,Q[0]),v=ep(a,rows[0],p),w=ep(b,rows[1],p);values.push([String(v),String(w)]);
    if(sq.has(String(v))&&sq.has(String(w))){yes=true;break;}
    Z=mul(r.D,Z,g,p);if(++n>1000)throw 0;
   }while(Z.toString()!==z.toString());
   if(!yes){veto=[String(p),values];break;}
  }
  first.push(veto);
 }
 return first;
}
for(let i=0;i<W.length;i++){
 const A=R[i*2],B=R[2*i+1],Q=W[i],all=[];
 for(const [a,v,M] of A.menus)for(const [b,w,N] of B.menus){const x=BigInt(M),y=BigInt(N),g=x<y?x:y;if(md(BigInt(v)-BigInt(w),g))continue;
  const cap=Math.max(Q[3]-A.r+a.length,Q[4]-B.r+b.length);
  all.push([Q[5].slice(0,-A.r)+a,Q[6].slice(0,-B.r)+b,BigInt(x>y?v:w),x>y?x:y,cap]);
 }
 all.sort((x,y)=>x[4]-y[4]);const best=all[0][4],S=[];
 let keep=[],caps={},ledger={};for(const z of all){const q=merge(Q,A,B,z),k=z[4];caps[k]=(caps[k]??0)+1;if(q.some(x=>!x))keep.push([z[4],z[0],z[1],String(z[2]),String(z[3]),q]);for(const e of q)if(e)ledger[e[0]]=(ledger[e[0]]??0)+1;}
 out.push({v:Q[1],best,keep,available:all.length,caps,ledger});
}
return out;

})();
if(records.map(x=>x.available).join()!=="260,485,60,60,60,60"||records.map(x=>x.best).join()!=="79,73,78,78,78,78"||records.some(x=>x.keep.length))throw Error("census");
```
