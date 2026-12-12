# Frankl 161: the one-varying K3+K2 chart has no 80-row lift

**Conditional exclusion, not a new bound.** In the seven-edge, split two-witness branch of the stabilized Frankl-161 model, the remaining \(n=15\) five-active-point \(K_3+K_2\) chart is impossible when exactly one other tight mark is constant on the \(x\)-edge bases. The both-constant chart and the remaining \(P_3+K_2\) cases are not addressed here.

The [forced empty/full split](https://github.com/eliottcassidy2000/math/commit/df4d37692784c26afe06e8f743d7271fcaee761c) gives the four bases for the constant mark \(y\), supported on active masks \(Y=\{30,29,27,7\}\) after removing \(y\). For the varying mark \(z\), the projected compatible budget gives 108 possible subfamily certificates. Each actual \(z\)-basis family contains one of these subfamilies: a search can keep whichever next basis omits the first still-unomitted mark or occupies the required empty/full bank. We only use forced rows from that selected subfamily, not an assumption that its actual family has no more bases.

Lift the certificates to the physical projected \(14\)-point ground by labelling all five inactive coordinates. Empty and full traces become actual five-bit masks. The marks and graph are as in the preceding note. In the calculations below \(H\) represents the original \(x\)-bearing rows after erasing their common \(x\).

## Restore the absorbers and their joins

The maximal \(x\)-free row \(M\) is the entire projected ground by the co-singleton shell. The two secondary bases \(E_u,E_v\) meet in a core containing all active points, since it contains all four \(y\)-bases. They both contain \(y,z\) and exactly the corresponding witness. Their inactive masks \(A,B\) satisfy \(A\cup B=I\). Enumerate the \(3^5\) choices of \((A,B)\) for each certificate.

Write \(P\) for the seven complete \(x\)-edge bases. Exactly three of them have a witness: \(E_u,E_v,M\). The four witness-free ones are \(y\)-bearing subsets of \(E_u\cap E_v\), and contain a \(y\)-basis. Their active masks are thus in \(\{7,15,23,27,29,30,31\}\). At least one is \(z\)-free, since \(z\) varies but is present in all three witness-bearing bases. Joining any \(x\)-free row to any member of \(P\) stays in \(P\), by joining with its two original lifts. In particular:
* all joins of the known witness-bearing members of \(P\) with selected \(y\)- or \(z\)-bases must stay in those three members;
* the four witness-free members must be closed under their mutual joins and under joins with those same basis rows, except that a join carrying a witness must equal the corresponding one of \(E_u,E_v,M\).

The replay starts with each allowed \(z\)-free candidate, closes it in this manner, and tries to fill out the four witness-free members. That enumerates a superset of the actual choices; it uses only these necessary facts and the original \(x\)-bearing row budget.

## Count in the original lift

The starting \(H\) rows are the full \(x\)-bearing shell, all three witness tags for every nonempty graph-edge union, and all unions of these packets with one \(y\)-basis, one selected \(z\)-basis, or one of each. The shell claimed here has 15 rows: the top and the 14 co-singletons still containing \(x\). Take actual OR-closure, and add the three known witness-bearing edge lifts. Re-close after adding each closed witness-free choice.

When \(t\) of the four witness-free complete edges have been selected, at least \(4-t\) more \(H\) rows are still needed. Indeed every starting shell or packet row carries a witness, and the only way a later union can omit both witnesses is if it uses witness-free rows alone. Their joins were already included in the chosen complete-edge closure. Thus we enforce \(|H_{\mathrm{forced}}|\le 76+t\) by exact cardinality without double-counting any lift or shell row.

The 108 certificates leave 604 absorber comparisons after the basis joins, 144 initial \(H\) budgets after the three known lifts, and 16 surviving \(z\)-free starts. There are four additional admitted extension steps and **no** complete witness-free four-row choice. This excludes the stated chart in the stabilized model. No inference is drawn about the other five-active-point branches or about general 161-row families.

## Exact replay

The first function is the compatible active-bank certificate enumerator from the preceding note; its first-bit and empty/full-bank recursion is unchanged. The second function restores individual inactive bits and takes physical unions. Run together in Node.js.

```js
function run(edges){
 const T=31,U=127,Ls=new Set([0]),bc=x=>{let n=0;for(;x;x&=x-1)n++;return n},pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n},bit=x=>1n<<BigInt(x);
 for(const e of edges)for(const s of [...Ls])Ls.add(e|s);Ls.delete(0);const L=[...Ls];
 const lt=(a,b)=>(a&b)===a;
 const shape=b=>L.reduce((c,s)=>c|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const shell=[63,95,127,126,125,123,119,111].reduce((c,x)=>c|bit(x),0n);
 let Ys=new Map();
 function enumY(cover,out,ys){
  if(pc(out)>5)return;
  if(cover===T){Ys.set(ys.reduce((s,y)=>s|bit(y),0n),ys);return}
  const pick=(T^cover)&-(T^cover);
  for(let a=0;a<=T;a++)if(!(a&pick)&&bc(a)>=3&&!ys.some(y=>lt(a,y)||lt(y,a)))
    enumY(cover|(T^a),L.reduce((c,x)=>c|bit(x|a),out),[...ys,a]);
 }
 enumY(0,0n,[]);
 let count=0,min=20,sol=[];
 for(const ys of Ys.values()){
  const A=[[],[]];
  for(let z=0;z<=U;z++){
   if((z&96)===96)continue;
   const raw=shape(z), both=ys.reduce((c,y)=>c|shape(z|y),0n);
   if(bc(z)>=3)A[0].push([z,raw,both]);
   A[1].push([z,raw&~bit(127),both&~shell]);
  }
  const visited=new Set();
  function go(m,zs,a,b,c,d){
   const cost=pc(a)+pc(b)+pc(c)+pc(d);
   if(cost>=20)return;
   const g=(zs.some(z=>z[0]===0)?1:0)|(zs.some(z=>z[0]===1)?2:0);
   const id=zs.map(([i,z])=>128*i+z).sort((a,b)=>a-b).join();
   if(visited.has(id))return;visited.add(id);count++;
   if(m===U&&g===3){min=Math.min(min,cost);sol.push({ys,zs,cost});return}
   const q=(U^m)&-(U^m);
   for(let i=0;i<2;i++)for(const [z,r,s] of A[i]){
    if((!q||z&q)&&(g&(1<<i)))continue;
    if(zs.some(([j,t])=>i===j?(lt(z,t)||lt(t,z)):i===0?lt(z,t):lt(t,z)))continue;
    go(m|(U^z),[...zs,[i,z]],i?a:a|r,i?b|r:b,i?c:c|s,i?d|s:d);
   }
  }
  go(0,[],0n,0n,0n,0n);
 }
 return {ys:Ys.size,count,min,sol};
}

function lift(R) {
 const Y=128,Z=256,uu=32,vv=64,I=31<<9,Top=(1<<14)-1,T=31;
 const sub=(a,b)=>(a&b)===a;
 const packs=[3,5,6,7,24,27,29,30,31].flatMap(s=>[s|uu,s|vv,s|uu|vv]);
 const shell=[Top,...Array.from({length:14},(_,b)=>Top^(1<<b))];
 const yr=R.sol[0].ys.map(s=>s|Y);
 function close(rows,newRows,limit){
  const S=new Set(rows),A=[...rows];for(const x of newRows)if(!S.has(x)){S.add(x);A.push(x);}
  for(let i=rows.length;i<A.length;i++){
   if(A.length>limit)return null;
   for(let j=0;j<i;j++){const z=A[i]|A[j];if(!S.has(z)){A.push(z);S.add(z);}}
  }return A.length<=limit?A:null;
 }
 let stat={zc:R.sol.length,absorbers:0,initial:0,seed:0,extend:0,finished:0},out=[];
 for(const {zs} of R.sol){
  const zr=zs.map(([g,s])=>s|Z|(g?I:0)), B=[...yr,...zr];
  const H0=close([], [...shell,...packs,...yr.flatMap(y=>packs.map(p=>p|y)),
    ...zr.flatMap(z=>packs.flatMap(p=>[p|z,...yr.map(y=>p|z|y)]) )], 76);
  if(!H0)continue;
  for(let i=0;i<32;i++)for(let j=0;j<32;j++){
   if((i|j)!==31)continue;
   const Eu=T|Y|Z|uu|(i<<9),Ev=T|Y|Z|vv|(j<<9);
   const P1=[Eu,Ev,Top];
   const valid=x=>(x&96)===96?x===Top:(x&96)===32?x===Eu:(x&96)===64?x===Ev:sub(x,Eu&Ev);
   if(P1.some(x=>B.some(y=>!valid(x|y))))continue;stat.absorbers++;
   const H1=close(H0,P1,76);if(!H1)continue;stat.initial++;
   const free=[];
   for(let h=0;h<32;h++)if(sub(h,i&j))for(let t of [7,15,23,27,29,30,31])for(let z of [0,Z]){
    const x=t|Y|z|(h<<9);if(B.every(w=>valid(w|x)))free.push(x);
   }
   const freeSet=new Set(free);
   function pclose(xs){
    const S=new Set(xs),A=[...xs];for(let i=0;i<A.length;i++){
     if(A.length>4)return null;
     for(const y of [...B,...A.slice(0,i)]){
       const x=A[i]|y;if(x&96){if(!valid(x))return null;continue;}
       if(!freeSet.has(x))return null;if(!S.has(x)){A.push(x);S.add(x);}
     }
    }return A.length<=4?A:null;
   }
   const seen=new Set();
   function go(ps,H){
    const id=[...ps].sort((a,b)=>a-b).join();if(seen.has(id))return;seen.add(id);
    if(ps.length===4){stat.finished++;if(out.length<25)out.push({zs,i,j,ps,H:H.length});return;}
    for(const x of free)if(!ps.includes(x)){
     const ps1=pclose([...ps,x]);if(!ps1)continue;
     // At least (4-current witness-free P rows) more H rows still needed.
     const h1=close(H,ps1,80-(4-ps1.length));if(!h1)continue;
     stat.extend++;go(ps1,h1);
    }
   }
   for(const s of free)if(!(s&Z)){
    const p=pclose([s]);if(!p)continue;const h=close(H1,p,80-(4-p.length));if(!h)continue;
    stat.seed++;go(p,h);
   }
  }
 }
 return {stat,out};
}
const answer=lift(run([3,5,6,24]));
if(Object.values(answer.stat).join()!=="108,604,144,16,4,0"||answer.out.length)
  throw Error(JSON.stringify(answer));
console.log(answer.stat);

```
