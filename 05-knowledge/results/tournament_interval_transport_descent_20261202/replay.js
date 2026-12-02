'use strict';

function board(n,b){
 let A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b>>>=1)if(b&1)A[i]|=1<<j;else A[j]|=1<<i;
 return A;
}
function paths(A){let res=[];function f(S,i,w){if(!S){res.push(w);return;}for(let j=0;j<A.length;j++)if((S>>j&1)&&(i<0||(A[i]>>j&1)))f(S^(1<<j),j,w.concat(j));}f((1<<A.length)-1,-1,[]);return res;}
function mods(A){const N=(1<<A.length)-1,R=[];for(let m=1;m<=N;m++){if((m&(m-1))===0)continue;let yes=true;for(let j=0;j<A.length;j++)if(!(m>>j&1)&& (A[j]&m)!==0&&(A[j]&m)!==m){yes=false;break;}if(yes)R.push(m);}return R;}
function inv(A,m){return A.map((v,i)=>m>>i&1?v^(m^(1<<i)):v);}
function move(path,m){
 let w=path.slice();
 for(let i=0;i<w.length;){if(!(m>>w[i]&1)){i++;continue;}let j=i;while(j<w.length&&(m>>w[j]&1))j++;
 for(let a=i,b=j-1;a<b;a++,b--)[w[a],w[b]]=[w[b],w[a]];
 i=j;
 }return w;}
function search(n){
  const visited=new Set;
  for(let b=0;b<2**(n*(n-1)/2);b++){
   let A=board(n,b),key=A.join();if(visited.has(key))continue;
   let v=paths(A),q=[{A,v,loop:[]}],seen=new Map([[key,q[0]]]);visited.add(key);
   for(let i=0;i<q.length;i++)for(let m of mods(q[i].A)){
    let x=q[i],y=inv(x.A,m),k=y.join(),p=x.v.map(w=>move(w,m));
    if(seen.has(k)){let z=seen.get(k),j=p.findIndex((w,j)=>w.join()!==z.v[j].join());if(j>=0)return {n,A,path:v[j],first:[...x.loop,m],second:z.loop,end:y,firstPath:p[j],secondPath:z.v[j]};}
    else{let z={A:y,v:p,loop:[...x.loop,m]};seen.set(k,z);q.push(z);visited.add(k);}
   }
  }
}

const ok=(b,m)=>{if(!b)throw Error(m);};
function cyc(A,i,j,k){let a=A[i]>>j&1,b=A[j]>>k&1,c=A[k]>>i&1;return a===b&&b===c;}
function deck(A){let a='';for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)a+=cyc(A,i,j,k)?'1':'0';return a;}
function size(A){
 if(A.length<=1)return 1;
 const ms=mods(A),top=(1<<A.length)-1;
 for(let i=0;i<A.length;i++)ms.push(1<<i);
 const strong=ms.filter(x=>ms.every(y=>!(x&y)||(x&y)===x||(x&y)===y));
 const sq=strong.filter(x=>x!==top&&!strong.some(y=>y!==top&&y!==x&&(x&y)===x));
 const vi=sq.map(x=>31-Math.clz32(x&-x));
 const q=vi.map(i=>vi.reduce((z,j,k)=>z|((A[i]>>j&1)<<k),0));
 let z=deck(q).includes('1')?2:1;
 if(z===1)for(let i=2;i<=sq.length;i++)z*=i;
 for(let x of sq){
  const I=Array.from({length:A.length},(_,i)=>i).filter(i=>x>>i&1);
  z*=size(I.map(i=>I.reduce((z,j,k)=>z|((A[i]>>j&1)<<k),0)));
 }
 return z;
}
for(let n=2;n<=6;n++){
 const bank=new Map;
 for(let k=0;k<2**(n*(n-1)/2);k++){
  const A=board(n,k),d=deck(A);
  if(bank.has(d))bank.get(d)[0]++;
  else bank.set(d,[1,size(A)]);
 }
 for(const [a,b] of bank.values())ok(a===b,'exact realization fibre');
 ok(!search(n),'no interval-transport monodromy');
 console.log(JSON.stringify({n,decks:bank.size}));
}
const X=[6,4,8,3],Y=inv(X,3);
ok(deck(X)===deck(Y)&&paths(X).length===5&&paths(Y).length===5,'module switch preserves five');
ok(paths(X).filter(p=>p[0]===0).length===2&&paths(Y).filter(p=>p[0]===0).length===1,'absolute starting port does not descend');
// Reentry board: transitive join of a triangle on 0,1,2 and two more
// children 3 and 4, then a cyclic link to singleton blocks 5 and 6.
const B=[58,60,57,48,32,64,31];
function sw(state,I,J){
 for(const mask of [I|J,I,J]){
  ok(mods(state.A).includes(mask)||(mask&(mask-1))===0,'valid braid module');
  state={A:inv(state.A,mask),v:state.v.map(p=>move(p,mask))};
 }
 return state;
}
const v=paths(B); ok(v.some(w=>w[0]<5&&w[w.length-1]<5),'reentry occurs'); const A0=7,B0=8,C0=16;
const p=sw(sw(sw({A:B,v},A0,B0),A0,C0),B0,C0);
const q=sw(sw(sw({A:B,v},B0,C0),A0,C0),A0,B0);
ok(p.A.join()===q.A.join()&&JSON.stringify(p.v)===JSON.stringify(q.v),'nontrivial overlapping swaps commute up to the braid');
console.log('Marked endpoint obstruction and repeated-visit braid control passed.');
