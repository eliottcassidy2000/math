# Frozen gap-wheel cutoff: a 71-node certificate at 271

[Riemann's wheels](https://github.com/eliottcassidy2000/math/commit/94b9f00642c307b23bb2022c8489fabad7f2f238) give cutoff 281 for the original 18 frozen depth-163 words. The word with left wing 9 and right wing 3299 admits **no wheel through 271**, with phases entirely unrestricted. A solver-free certificate checks 71 branches. The independently checked progressions below give cutoff **277 for 16 of the 18**. The uncovered cases in that list are the words with right wings 3299 and 3659. HiGHS declares the 3299 instance infeasible at 277 as well; the 271 proof does not depend on that solver judgment.

## Spend both lost capacity and overlap

As usual, freeze only primes with a single legal phase and project to the remaining half-offsets. Supply nonnegative integer weights. Let S be their sum, and let A be the sum of the maximum legal phase weight for each nonforced prime. A naive weight obstruction only works if A<S. Here S=100000005 and A=S+260692, so it does not work.

Any cover can be augmented to choose one phase at each prime with a nonempty phase menu. For each choice pay the loss from that prime's maximum. Also pay each gap's weight each time it is covered beyond its first covering phase. In a complete cover the sum of those two payments is exactly A−S. Both partial payments are monotone. This rules out every phase losing more than 260692, and it forbids two hits on any gap heavier than 260692. Eighty-eight gaps are that heavy; there are only 173 remaining phase choices. Branch on the uncovered gap or unassigned prime with the fewest available choices. The integer replay finds no leaf. The weights were suggested by the fractional relaxation, but no LP solver is needed to check the certificate.

The literal positive 277 witnesses use separate full-primorial progressions. Check their designated and intervening sites directly. A positive witness does not prove prime occurrence; as before, the consequence for infinitely many consecutive prime runs is conditional on Dickson's conjecture. Neither claim applies to the newer shifted depth-164 or depth-167 witnesses.

The same script can also produce the Boolean instance for the 3299 word through 277 (1,220 phase variables, 41 prime constraints and 89 projected gap constraints). Save the code as a Node script and use the `--smt277` flag. The positive replay and the bounded weighted proof are independent of a SAT implementation.

```js

const seed="199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879";
const words=[[-9,"9","3297"],[-9,"9","3299"],[-9,"9","3657"],[-9,"9","3659"],[-9,"9","3693"],[-9,"9","3695"],[-9,"9","5457"],[-9,"9","5459"],[-9,"9","5493"],[-9,"9","5495"],[-17,"89","329"],[-17,"89","365"],[-17,"89","369"],[-17,"89","545"],[-17,"89","549"],[-24,"789","32"],[-24,"789","36"],[-24,"789","54"]];
const certs=[[0,"1wof5rl3uof9j5zpeikmgxl60tr3os6nzvdp8dwvlyxcqju7r26uzps8sshc3zn6uxfeidffz"],[2,"3eogctbjtega1v7nzp1lr7fuv2uuqzgy8ev9h9kugge1nldu8kzxr18zl0zbh8z651056sa8h"],[4,"2ewtjzjzj5slzlgskyf2vd8ejcepe8m5sdp1mcxf0rejb77xiazesv9b3ttv1c5pguub2k9ab"],[5,"1tmn3oa7v7xadvms2b2ohd95nwysh6hs5ylvd2e0t4g0xjd1xxmx8mu6y2zbjjvnmsxo0dee5"],[6,"559g1ad4kl0h6nvjgqaavxsn6xp9e7rm7x8cjr1dhmrsdvjfm7lwrwpjspmemqlhtbswlaoe5"],[7,"5sgp7a7pqj5ir9jc8vcul39i71czcd2xg8w3y0bvapr6x12ftasc1rgkfso1dexuia8nzl5wt"],[8,"4ay1htob7e3h2232brr2ofaum6sdbxwjq72tr25hft5kef58huy7a2m6xnqwx2mg1goav5iz"],[9,"5fy7u3aj75aq3an2rnsvpwp8fmsqvdzq3qesl94chz8mv4012n3lprjtccfhv44ln23rkiokz"],[10,"4106s2c4laeaqultmpqgycwnz68qb6z5gsbagh2cqom1901g03qy15544wruze9jryxt7f5h5"],[11,"2n08xy60i6z5qv900st3purnhwp14li4120c583yj3vf2wah6c7bqh3oja3t7qeecipp03zx5"],[12,"4tg306ntzu6h5jee0oa3xhk5pi4nlxakhip5h1j5xjcyyw83egyoyzmu0ripqdhzu60o5vaqb"],[13,"527y9bmzcbx2qt92c7m4g9ccnorho1imdvpb6901qjxtq4hn6bkhly9boikntgzdl6u95tmhn"],[14,"3umj8s47fsy3cj5njvjzvt82scld5zot9mlo0eqlghs5fse4e29zu9xigsg3zmva8at3brvgz"],[15,"2wc6ldzmlqdqfdxzun3bds5ohsxb9l8z77un19j8ibpjice0fvk8wlh1pw0lum0rbiudsnm2h"],[16,"ysduwbhzzbn4kxkyglgsi974jh7blbhhxflvvuce580mprnq2aceanhfx16gon9dgmh1mbtn"],[17,"ntsx2w59sx09fgygum15exyocracs2mwqfaru9qqo81egsnnh60imwewuzq07a1fali48cuh"]];
const weights=[1202759,1122980,835351,1030323,1589020,1270955,279448,672487,728474,968330,1211434,581575,1222802,1282840,1550960,1154338,1307214,766533,1366465,1617572,1129727,918656,685449,1916017,543374,1138035,1125501,1801083,1331586,1029024,706113,1868328,1402363,1655773,1696207,1302681,1766268,1234696,1096321,1172118,509099,1340404,1808290,1728209,1564285,812406,872223,1190225,411271,2138032,1543620,951489,258977,437513,893952,1243617,1056458,915230,882873,1059577,1627506,1497653,1164785,943782,1084409,965344,906093,1402392,1136917,1068824,754667,1145510,351192,1457711,1564898,889962,441825,272956,616785,1821895,1231939,798535,1436250,1187174,605531,643505,1642811,1008305,1431919];
const primes=N=>{const R=[];for(let p=3;p<=N;p+=2)if(R.every(r=>p%r))R.push(p);return R;};
const mod=(x,p)=>(x%p+p)%p;
function board(k){
 const [a,l,r]=words[k],M=[a];for(const s of l+seed+r)M.push(M.at(-1)+Number(s));
 const h=new Set(M),U=Array.from({length:M.at(-1)-a+1},(_,i)=>i+a).filter(x=>!h.has(x));return {M,U};
}
function menus(k,cap){
 const {M,U}=board(k), A=primes(cap).map(p=>{
  const h=new Set(M.map(x=>mod(x,p)));
  const opts=Array.from({length:p},(_,r)=>r).filter(r=>!h.has(r)).map(r=>[r,U.filter(x=>mod(x,p)===r)]);
  if(!opts.length)throw Error("inadmissible");
  return {p,opts};
 });
 const forced=new Set(A.filter(g=>g.opts.length===1).flatMap(g=>g.opts[0][1]));
 return {left:U.filter(x=>!forced.has(x)),options:A.filter(g=>g.opts.length>1).map(({p,opts})=>({p,opts:opts.map(([r,u])=>[r,u.filter(x=>!forced.has(x))]).filter(([r,u])=>u.length)}))};
}
const audit=(d,cap,w)=>{
 const idx=new Map(d.left.map((x,i)=>[x,i])),sum=w.reduce((s,x)=>s+x,0),G=d.options.filter(x=>x.p<=cap).map(g=>({p:g.p,max:Math.max(...g.opts.map(z=>z[1].reduce((s,x)=>s+w[idx.get(x)],0))),opts:g.opts}));
 const budget=G.reduce((s,g)=>s+g.max,0)-sum;
 const many=d.left.length,by=Array.from({length:many+G.length},()=>[]),big=1n<<BigInt(many),full=big-1n,every=(1n<<BigInt(G.length))-1n;
 const bit=Array.from({length:many},(_,i)=>1n<<BigInt(i)),hb=bit.reduce((s,b,i)=>w[i]>budget?s|b:s,0n),gbit=G.map((_,i)=>1n<<BigInt(i));
 let nn=0;
 G.forEach((g,i)=>g.opts.forEach(([r,u])=>{const ax=u.map(x=>idx.get(x)),loss=g.max-ax.reduce((s,x)=>s+w[x],0);if(loss>budget)return;const mask=ax.reduce((s,j)=>s|bit[j],0n);const o={i,r,mask,ax,loss};nn++;by[many+i].push(o);ax.forEach(j=>by[j].push(o));}));
 let count=0,leaves=0,out=null;
 function dfs(seen,used,lev,spent,path){
  count++;
  if(used===every){leaves++;if(seen===full){out=path.slice();return true;}return false;}
  let opt=null;
  for(let j=0;j<by.length;j++){
    if(j<many?(seen&bit[j]):(used&gbit[j-many]))continue;
    const now=[];for(const o of by[j]){
     if((used&gbit[o.i])||(o.mask&seen&hb))continue;
     let a=spent+o.loss;if(a>budget)continue;
     for(const u of o.ax)if(seen&bit[u])a+=w[u];
     if(a<=budget)now.push([o,a]);
    }
    if(!now.length)return false;
    if(opt===null||now.length<opt.length)opt=now;
  }
  for(const [o,a] of opt){path.push([G[o.i].p,o.r]);if(dfs(seen|o.mask,used|gbit[o.i],lev+1,a,path))return true;path.pop();}
  return false;
 }
 if(budget>=0)dfs(0n,0n,0,0,[]);
 return {sum,budget,nh:w.filter(x=>x>budget).length,nn,count,leaves,out};
};
const C=audit(menus(1,271),271,weights);
if(C.sum!==100000005||C.budget!==260692||C.nh!==88||C.nn!==173||C.count!==71||C.out)throw Error("271 proof");
const pp=primes(277).map(BigInt);
for(const [id,word] of certs){
 const t=Array.from(word).reduce((s,c)=>36n*s+BigInt(parseInt(c,36)),0n);
 const {M,U}=board(id);
 const hit=x=>pp.some(p=>(t+2n*BigInt(x))%p===0n);
 if(!(t%2n)||M.some(hit)||U.some(x=>!hit(x)))throw Error("bad witness "+id);
}
if(process.argv.includes("--smt277")){
 const {left,options}=menus(1,277),inv=new Map(left.map(x=>[x,[]]));
 const sm=["(set-logic QF_FD)"];
 for(const {p,opts} of options){
  const vs=[];
  for(const [r,ss] of opts){const a="v_"+p+"_"+r;vs.push(a);sm.push("(declare-const "+a+" Bool)");for(const x of ss)inv.get(x).push(a);}
  if(vs.length>1)sm.push("(assert ((_ at-most 1) "+vs.join(" ")+"))");
 }
 for(const vs of inv.values())sm.push("(assert (or "+vs.join(" ")+"))");
 console.log([...sm,"(check-sat)"].join("\n"));
}else console.log({lower:C,upperWitnesses:certs.length});

```
