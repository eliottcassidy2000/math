# No depth-82 gap-fourteen height-three prime window starts at or below 10^22

For a window of **83 consecutive prime gaps at most 14**, starting at a prime \(5<p\le10^{22}\), the half-gap apex at depth 82 is at most 2. This is a finite exact verification. Above that range, depth 83 is unconditional, and the residue-admissibility model has depth-82 height-three examples. Both statements are local to the cap. There is no binary entry claim for cap 14 or proof of Gilbreath.

## Independent depth-83 certificate

[Nemenyi's sharp bound](https://github.com/eliottcassidy2000/math/commit/bffc418a6286735fae73fb61c67bb051b70d2a9f) gives the same bank of 72 oriented depth-82 witnesses. Here is a complementary replay using the [depth-100 edge-state and prime-mask algorithm](https://github.com/eliottcassidy2000/math/commit/f42476a0aa77ddf3ccb30ac4ea185005e06a4404).

The flat branch with no 4 has last possible height 3 at depth 58. In the remaining branch, mark the leftmost 4 in the last row \(j\) with a 4; the whole ancestor interval on that row is in {1,4}. At raw apex depth 80, after the five prime masks at 17,19,23,29,31 and before the Pascal read, all 636 residue-tagged wing paths have \(j=20\). This already rules out every other \(j\) at 82 and 83: restrict a longer word to 81 gaps containing the full distinguished anchor. The row-\(j\) constraints, its earliest 4, and the missing residues are all inherited; no inheritance of the terminal Pascal read is assumed.

At depth 83 there are 78 paths through these five masks. Each has exactly six 4s on row 20. Since \(83-20=63\), *every* position is tapped by the terminal Pascal read. Six is even, so all fail to produce a 3, without requiring the higher-prime sieve. At depth 82, all 168 paths through the five masks have odd Pascal read; the remaining primes downselect to 72 distinct fully admissible words, 36 reversal pairs. All 72 literal apexes are 3. Small actual prime starts are checked separately below.

## Finite exclusion through 10^22

Adapt the [offset-CRT sieve used on the six earlier height-four candidates](https://app.slack.com/archives/C0CR5PHT4LR/p1797067790278439). For each of the 72 words form the 84 marked offsets \(s\). At each prime \(q\), the possible starts are exactly the residues outside \(\{-s\pmod q\}\) for the test that no site is divisible by \(q\). Combine these through \(q=53\) on the wheel \(53\#=32,589,158,477,190,044,730\). This gives **9,722** word/residue pairs. The least positive start in any class is **2,414,844,279,617,117**. Thus every resulting marked site is above every sieving prime.

Enumerating positive representatives through \(10^{22}\) gives **2,983,253** word/start pairs. No pair survives divisibility testing at primes 59 through 3000. Actual starts 7 through 83 are checked directly by listing the primes up to 2000: 13 qualifying 83-gap windows, all with apex at most 1. For other starts every full-admissibility filter used to generate the 72-word bank is necessary, since no relevant prime modulus exceeds 83. Thus the finite exclusion concerns actual consecutive primes, not only random or wheel-sampled candidates.

## What the boundary does not reconstruct

The [Hoffman–Singleton switch reconstruction](https://github.com/eliottcassidy2000/math/commit/baaddd9baf73eff9af30ad32321ab1288b68d921) prompted the reverse question here: can one recover the arithmetic admissibility state from the two cellular-automaton edges? No, even with the span and the endpoint wheel lift. The two height-four anchors `16653645` and `16653465` have span 72, left-edge vector `15544444`, right-edge vector `51100004`, and both can start at residue 17 mod 15015. Each anchor is admissible through every modulus. Append `426756432663166` to each. Their row-7 words both read one 4 followed by fifteen 1s, giving the same literal apex 3. But the first complete word misses residue 12 mod 19 and is fully admissible; the second replaces offset 54 by 50, thereby exhausting mod 19. The two-sided edge vectors determine the comparison dynamics of these extensions, not their residue legality. Keep both states in the matrix join.

## Witness list and replay

```text
12343216365612345634656132726343327212765456765612165676546561323423613654321276543
12343216365612345634656132726343327212765456765612165676564561323423613654321276543
12343216365612345636456132726343327212765456765612165676546561323423613654321276543
12343216365612345636456132726343327212765456765612165676564561323423613654321276543
12343216365612345636636132726343327212765456765612165676546561323423613654321276543
12343216365612345636636132726343327212765456765612165676564561323423613654321276543
12343216365612345672456132726343327212765456765612165676542367323423613654321276543
12343216365612345672456132726343327212765456765612165676546561323423613654321276543
12343216365612345672456132726343327212765456765612165676564561323423613654321276543
12343216365612345672636132726343327212765456765612165676542367323423613654321276543
12343216365612345672636132726343327212765456765612165676546561323423613654321276543
12343216365612345672636132726343327212765456765612165676564561323423613654321276543
12343216365612345676236132726343327212765456765612165676542367323423613654321276543
12343216365612345676236132726343327212765456765612165676546561323423613654321276543
12343216365612345676236132726343327212765456765612165676564561323423613654321276543
31234321636561234563465613272634332721276545676561216567654656132342361365432127654
31234321636561234563465613272634332721276545676561216567656456132342361365432127654
31234321636561234563645613272634332721276545676561216567654656132342361365432127654
31234321636561234563645613272634332721276545676561216567656456132342361365432127654
31234321636561234563663613272634332721276545676561216567654656132342361365432127654
31234321636561234563663613272634332721276545676561216567656456132342361365432127654
31234321636561234567245613272634332721276545676561216567654236732342361365432127654
31234321636561234567245613272634332721276545676561216567654656132342361365432127654
31234321636561234567245613272634332721276545676561216567656456132342361365432127654
31234321636561234567263613272634332721276545676561216567654236732342361365432127654
31234321636561234567263613272634332721276545676561216567654656132342361365432127654
31234321636561234567263613272634332721276545676561216567656456132342361365432127654
31234321636561234567623613272634332721276545676561216567654236732342361365432127654
31234321636561234567623613272634332721276545676561216567654656132342361365432127654
31234321636561234567623613272634332721276545676561216567656456132342361365432127654
34567212345631632432316546567656121656765456721272334362723163267654321656361234321
34567212345631632432316546567656121656765456721272334362723163627654321656361234321
34567212345631632432316546567656121656765456721272334362723163663654321656361234321
34567212345631632432316546567656121656765456721272334362723165427654321656361234321
34567212345631632432316546567656121656765456721272334362723165463654321656361234321
34567212345631632432316546567656121656765456721272334362723165643654321656361234321
34567212345631632432316564567656121656765456721272334362723163267654321656361234321
34567212345631632432316564567656121656765456721272334362723163627654321656361234321
34567212345631632432316564567656121656765456721272334362723163663654321656361234321
34567212345631632432316564567656121656765456721272334362723165427654321656361234321
34567212345631632432316564567656121656765456721272334362723165463654321656361234321
34567212345631632432316564567656121656765456721272334362723165643654321656361234321
34567212345631632432376324567656121656765456721272334362723163267654321656361234321
34567212345631632432376324567656121656765456721272334362723163267654321656361234365
34567212345631632432376324567656121656765456721272334362723163267654321656361234545
34567212345631632432376324567656121656765456721272334362723163627654321656361234321
34567212345631632432376324567656121656765456721272334362723163627654321656361234365
34567212345631632432376324567656121656765456721272334362723163627654321656361234545
34567212345631632432376324567656121656765456721272334362723165427654321656361234321
34567212345631632432376324567656121656765456721272334362723165427654321656361234365
34567212345631632432376324567656121656765456721272334362723165427654321656361234545
45672123456316324323165465676561216567654567212723343627231632676543216563612343213
45672123456316324323165465676561216567654567212723343627231636276543216563612343213
45672123456316324323165465676561216567654567212723343627231636636543216563612343213
45672123456316324323165465676561216567654567212723343627231654276543216563612343213
45672123456316324323165465676561216567654567212723343627231654636543216563612343213
45672123456316324323165465676561216567654567212723343627231656436543216563612343213
45672123456316324323165645676561216567654567212723343627231632676543216563612343213
45672123456316324323165645676561216567654567212723343627231636276543216563612343213
45672123456316324323165645676561216567654567212723343627231636636543216563612343213
45672123456316324323165645676561216567654567212723343627231654276543216563612343213
45672123456316324323165645676561216567654567212723343627231654636543216563612343213
45672123456316324323165645676561216567654567212723343627231656436543216563612343213
45672123456316324323763245676561216567654567212723343627231632676543216563612343213
45672123456316324323763245676561216567654567212723343627231636276543216563612343213
45672123456316324323763245676561216567654567212723343627231654276543216563612343213
54543216365612345672456132726343327212765456765612165676542367323423613654321276543
54543216365612345672636132726343327212765456765612165676542367323423613654321276543
54543216365612345676236132726343327212765456765612165676542367323423613654321276543
56343216365612345672456132726343327212765456765612165676542367323423613654321276543
56343216365612345672636132726343327212765456765612165676542367323423613654321276543
56343216365612345676236132726343327212765456765612165676542367323423613654321276543
```

```js
function cap7anchors(){
 const P=[3,5,7,11,13],W=15015,V=new Uint8Array(W),G=new Map(),key=(x,a,b,c)=>x*343+(a-1)*49+(b-1)*7+c-1;
 for(let i=0;i<W;i++)V[i]=+P.every(p=>i%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=7;a++){const y=(x+2*a)%W;if(!V[y])continue;for(let b=1;b<=7;b++){const z=(y+2*b)%W;if(!V[z])continue;for(let c=1;c<=7;c++){const t=(z+2*c)%W;if(!V[t])continue;const e=[];for(let d=1;d<=7;d++){if(!V[(t+2*d)%W])continue;const e1=Math.abs(a-b),e2=Math.abs(b-c),e3=Math.abs(c-d),k=Math.abs(Math.abs(e1-e2)-Math.abs(e2-e3));if(k===0||k===4)e.push([key(y,b,c,d),d,+(k===4)]);}G.set(key(x,a,b,c),e)}}}
 const Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
 const a=[],sites=[],bits=[],bank=new Set(),A=Array.from({length:51},()=>[]);let max=0,ncalls=0,total=0,wmax=0,ex=null;
 function walk(k,x){
   if(++ncalls>30000000)throw Error("limit");
   for(const [v,g,b] of G.get(k)){
    const s=sites.at(-1)+2*g;
    const n=bits.length,nn=sites.length+1;
    sites.push(s);
    if(Q.some(p=>p<=nn&&new Set(sites.map(x=>x%p)).size===p)){sites.pop();continue;}
    if(n+3>wmax)wmax=n+3;
    bits.push(b);a.push(g);let z=0;
    for(let t=n;;t=(t-1)&n){z^=bits[t];if(!t)break;}
    if(z&&n+3<=50)A[n+3].push({x,w:[...a]});
    if(z&&n+3>=max){if(n+3>max){bank.clear();total=0;max=n+3;ex={x,w:a.join("")}} bank.add(a.join(""));total++;}
    walk(v,x);a.pop();bits.pop();sites.pop();
   }
 }
 for(const k of G.keys()){
  let x=k/343|0; a.push((k%343/49|0)+1,(k%49/7|0)+1,k%7+1);sites.push(0,2*a[0],2*(a[0]+a[1]),2*(a[0]+a[1]+a[2]));
  walk(k,x);sites.length=0;a.length=0;
 }
 return A;
}
function edge(a){const r=[];for(let x=a;x.length;x=x.slice(1).map((y,i)=>Math.abs(y-x[i])))r.push(x.at(-1));return r;}
function smart(A,start,end,T=100){
 const P=[3,5,7,11,13],N=15015,U=new Uint8Array(N),Q=[17,19,23,29,31],full=Q.map(p=>2**p-1);
 for(let i=0;i<N;i++)U[i]=+P.every(p=>i%p);
 const out=[];
 for(let j=start;j<=end;j++){
   let paths=0,hit=0,vis=0,witness=null,verified=0;const words=new Set(),hist={};const h=T-j,opts=Array.from({length:h+1},(_,a)=>+((a&h)===a));
   const memoL=new Map(),memoR=new Map();
   function step(mask,n){const next=Array(Q.length);for(let k=0;k<Q.length;k++){const p=Q[k],a=mask[k]|(1<<((n%p+p)%p));if(a===full[k])return null;next[k]=a;}return next;}
   function moves(x,e,dir,fn){
    for(let g=1;g<=7;g++){
      const y=(x+2*g*dir+N)%N;if(!U[y])continue;const ep=[g];
      for(let t=0;t<j-1;t++)ep.push(Math.abs(ep[t]-e[t]));const z=Math.abs(ep[j-1]-e[j-1]);
      if(z===1||(dir===1&&z===4))fn(y,ep,g,z);
    }
   }
   function len(x,e,d){
     const M=d===1?memoR:memoL,k=x+":"+e.join("");if(M.has(k))return M.get(k);let b=0;
     moves(x,e,d,(y,ep)=>b=Math.max(b,1+len(y,ep,d)));M.set(k,b);return b;
   }
   for(const {x,w} of A[j]){
    const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
    const init=Q.map(p=>s.reduce((a,b)=>a|(1<<(b%p)),0));
    const re=edge(w.slice(-j)),le=edge(w.slice(0,j).reverse());
    const n=s.at(-1),rx=(x+n)%N;
    const rm=j<=32?len(rx,re,1):h;
    function left(y,e,k,m,L,lg=[]){
      if(j<=32&&L+len(y,e,-1)+rm<h)return;
      if(++vis>8000000)throw Error("limit "+j);
      function right(y,e,k,m,R,par,rg=[],nmark=1){
        if(j<=32&&L+R+len(y,e,1)<h)return;
        if(++vis>8000000)throw Error("limit "+j);
        if(L+R===h){paths++;hit+=par;hist[nmark]=(hist[nmark]??0)+1;if(par){const a=[...lg].reverse().concat(w,rg),p=[0];for(const g of a)p.push(p.at(-1)+2*g);if(![37,41,43,47,53,59,61,67,71,73,79,83,89,97].some(q=>q<=p.length&&new Set(p.map(z=>z%q)).size===q)){verified++;witness??=a.join("");words.add(a.join(""));}}return;}
        moves(y,e,1,(z,f,g,v)=>{const p=k+2*g,b=step(m,p);if(b)right(z,f,p,b,R+1,par^(v===4?opts[L+R+1]:0),[...rg,g],nmark+Number(v===4));});
      }
      if(L+rm>=h)right(rx,re,n,m,0,opts[L]);
      if(L<h)moves(y,e,-1,(z,f,g)=>{const p=k-2*g,b=step(m,p);if(b)left(z,f,p,b,L+1,[...lg,g]);});
    }
    left(x,le,0,init,0);
   }
   out.push({j,paths,hit,vis,witness,verified,words:[...words].sort(),hist,memo:memoL.size+memoR.size});
 }
 return out;
}
function sieve82(words,X=10n**22n){
 const P=[];for(let n=2;n<=3000;n++)if(P.every(q=>n%q))P.push(n);
 const base=P.filter(q=>q<=53),remain=P.filter(q=>q>53);let seen=0,survive=0,totalclasses=0,smallest=null,first=null;
 for(const w of words){
  const a=[0];for(const g of w)a.push(a.at(-1)+2*Number(g));
  let M=1n,C=[0n];
  function holes(q){const U=new Uint8Array(q).fill(1);for(const j of a)U[(q-j%q)%q]=0;return U;}
  for(const q of base){const H=holes(q),D=[],p=BigInt(q),m=Number(M%p);
    for(const x of C){const r=Number(x%p);for(let k=0;k<q;k++)if(H[(r+k*m)%q])D.push(x+BigInt(k)*M);}
    C=D;M*=p;
  }
  const F=remain.map(q=>[BigInt(q),holes(q)]);totalclasses+=C.length;
  for(const c of C){let x=c||M;if(smallest===null||x<smallest)smallest=x;for(;x<=X;x+=M){seen++;if(F.every(([q,H])=>H[Number(x%q)])){survive++;first??=String(x);}}}
 }
 return {seen,survive,totalclasses,smallest:String(smallest),first};
}
const A=cap7anchors(),R80=smart(A,3,50,80);
if(String(R80.filter(r=>r.paths>0).map(r=>r.j))!=="20"||R80[17].paths!==636)throw Error("depth-80 prefix filter");
const [R82]=smart(A,20,20,82),[R83]=smart(A,20,20,83);
if(R82.paths!==168||R82.hit!==168||R82.verified!==72||R82.words.length!==72||
   !R82.words.every(w=>R82.words.includes([...w].reverse().join("")))||
   R83.paths!==78||R83.hit!==0||R83.hist[6]!==78)throw Error("sharp bank");
function apex(a){while(a.length>1)a=a.slice(1).map((b,i)=>Math.abs(b-a[i]));return a[0];}
if(R82.words.some(w=>apex([...w].map(Number))!==3))throw Error("literal apex");
const checked=sieve82(R82.words);
if(checked.survive||checked.seen!==2983253||checked.totalclasses!==9722||
   checked.smallest!=="2414844279617117")throw Error("sieve census");
const primes=[];for(let n=2;n<=2000;n++)if(primes.every(p=>n%p))primes.push(n);
for(let i=0;primes[i]<=83;i++)if(primes[i]>5)for(const count of [83,84]){
 const gaps=primes.slice(i+1,i+1+count).map((p,j)=>(p-primes[i+j])/2);
 if(gaps.length!==count||gaps.every(g=>g<=7)&&apex(gaps)>2)throw Error("small starts");
}
const bad=w=>{const s=[0];for(const g of w)s.push(s.at(-1)+2*g);return primes.filter(p=>p<=s.length&&new Set(s.map(x=>x%p)).size===p);};
const v=[..."16653645"].map(Number),w=[..."16653465"].map(Number),tail=[..."426756432663166"].map(Number);
const key=v=>[v.reduce((a,b)=>a+b,0),edge(v).join(""),edge([...v].reverse()).join("")].join(":");
if(key(v)!==key(w)||bad(v).length||bad(w).length||bad(v.concat(tail)).length||
   String(bad(w.concat(tail)))!=="19"||apex(v.concat(tail))!==3||apex(w.concat(tail))!==3)
 throw Error("loss under the two-sided boundary read");
console.log({checked,words:R82.words});
```
