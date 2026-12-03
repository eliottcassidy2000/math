"use strict";

const E=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>[i,i+j+1])).flat(), U=1023;
function dv(x,edges=U){let r=Array(5).fill(0);for(let k=0;k<10;k++)if(edges>>k&1){let [i,j]=E[k],s=x>>k&1?1:-1;r[i]+=s;r[j]-=s;}return r;}
const bitpar=x=>{x^=x>>4;x^=x>>8;return (0x6996>>(x&15))&1};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const labs=new Map();
for(let x=0;x<=U;x++){const k=dv(x).join(',');if(!labs.has(k))labs.set(k,[]);labs.get(k).push(x);}
const pairs=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)pairs.push((1<<i)|(1<<j));
const single=E.map((_,i)=>1<<i);
const pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
function optimal(X,Q){
 const D=[...new Set(X.flatMap((x,i)=>X.slice(i+1).map(y=>x^y)))];
 const L=D.length,full=(1n<<BigInt(L))-1n;
 const cov=[...new Map(Q.map(q=>[D.reduce((s,d,i)=>bitpar(d&q)?s|(1n<<BigInt(i)):s,0n),q])).entries()].filter(([x])=>x);
 const use=D.map((_,i)=>cov.map(([m],j)=>m>>BigInt(i)&1n?j:-1).filter(j=>j>=0));
 let B=[], v=full;
 while(v){const s=cov.map(([m])=>pop(v&m)),t=s.indexOf(Math.max(...s));if(s[t]===0)throw Error('not separable');B.push(t);v&=~cov[t][0];}
 const seen=new Map();
 function fix(v,S){if(!v){if(S.length<B.length)B=S;return;}if(S.length>=B.length-1)return;
  const old=seen.get(v);if(old!==undefined&&old<=S.length)return;seen.set(v,S.length);
  const s=cov.map(([m])=>pop(v&m));if(S.length+Math.ceil(pop(v)/Math.max(...s))>=B.length)return;
  let j=-1;for(let i=0;i<L;i++)if((v>>BigInt(i)&1n)&&(j<0||use[i].length<use[j].length))j=i;
  for(let i of use[j].slice().sort((a,b)=>s[b]-s[a]))fix(v&~cov[i][0],[...S,i]);
 }
 fix(full,[]);
 const A=(1n<<BigInt(X.length))-1n;
 const Q2=[...new Set(Q.map(q=>X.reduce((s,x,i)=>bitpar(q&x)?s|(1n<<BigInt(i)):s,0n)).map(b=>b<(A^b)?b:A^b))].filter(Boolean);
 const memo=new Map();
 function adapt(s){const sz=pop(s);if(sz<=1)return 0;if(memo.has(s))return memo.get(s);
  const lb=Math.ceil(Math.log2(sz));let k=Infinity;const cand=Q2.map(b=>[s&b,s&~b]).filter(([a,b])=>a&&b).sort(([a,b],[c,d])=>Math.max(pop(a),pop(b))-Math.max(pop(c),pop(d)));
  for(const [a,b] of cand){if(1+Math.max(Math.ceil(Math.log2(pop(a))),Math.ceil(Math.log2(pop(b))))>=k)continue;k=Math.min(k,1+Math.max(adapt(a),adapt(b)));if(k===lb)break;}
  memo.set(s,k);return k;
 }
 return {fixed:B.length,adaptive:adapt(A),panel:B.map(i=>cov[i][1]),differences:D.length};
}
function all(){
 let tab={},ex={},best={gap:0},n=0;
 for(const [k,S] of labs){
  const zero=k==='0,0,0,0,0', X=zero?S.filter(x=>!(x&1)):S;
  const Q=pairs;
  const r=optimal(X,Q);
  const label=[X.length,r.fixed,r.adaptive].join(':');tab[label]=(tab[label]||0)+1;
  if(!ex[label])ex[label]={k,panel:r.panel};
  if(!zero&&r.fixed-r.adaptive>best.gap)best={k,len:X.length,...r,gap:r.fixed-r.adaptive};
  n++;
 }
 return {n,tab,examples:ex,best,zero:optimal(labs.get('0,0,0,0,0').filter(x=>!(x&1)),pairs)};
}

function rank(V){const piv=[];for(let x of V)for(let i=9;i>=0;i--)if(x>>i&1){if(piv[i])x^=piv[i];else{piv[i]=x;break;}}return piv.filter(Boolean).length;}
function diffCheck(){
 let total=0;
 for(const [k,X] of labs){
  const d=k.split(',').map(Number), differences=new Set(X.flatMap(x=>X.map(y=>x^y)));
  let free=0;for(const z of differences)free|=z;
  const reach=Array.from({length:5},(_,i)=>1<<i);
  for(let t=0;t<10;t++){let [a,b]=E[t];if(!(X[0]>>t&1))[a,b]=[b,a];reach[a]|=1<<b;}
  for(let t=0;t<5;t++)for(let v=0;v<5;v++)if(reach[v]>>t&1)reach[v]|=reach[t];
  let byScc=0;
  for(let t=0;t<10;t++){let [a,b]=E[t];if((reach[a]>>b&1)&&(reach[b]>>a&1))byScc|=1<<t;}
  if(free!==byScc)throw Error('variable edges');
  const cyclesFree=[];
  for(let z=0;z<=U;z++){
   const zdeg=Array(5).fill(0); for(let t=0;t<10;t++)if(z>>t&1){const [a,b]=E[t];zdeg[a]^=1;zdeg[b]^=1;}
   const even=zdeg.every(a=>!a);
   if(even&&(z&~free)===0)cyclesFree.push(z);
   let okay=even;
   if(okay)for(let S=0;S<32;S++){
    let l=0,c=0;for(let i=0;i<5;i++)if(S>>i&1)l+=d[i];
    for(let i=0;i<10;i++)if(!(z>>i&1)){const [a,b]=E[i];c+=(S>>a^S>>b)&1;}
    if(Math.abs(l)>c){okay=false;break;}
   }
   if(differences.has(z)!==okay)throw Error('cut mismatch');
   total++;
  }
  if(rank(differences)!==rank(cyclesFree))throw Error('span');
 }
 return total;
}
function board(x){
 const n=10,rows=Array(n).fill(0);
 const put=(a,b,s)=>{rows[s?a:b]|=1<<(s?b:a);};
 const mix=new Map();
 for(let k=0;k<10;k++){const [i,j]=E[k],b=x>>k&1;mix.set(i+','+(9-j),b);mix.set(j+','+(9-i),1-b);}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)put(i,j,mix.get(i+','+j)??1);
 return rows;
}
function complement(T){
 const A=Array(10).fill(0);
 for(let a=0;a<10;a++)for(let b=a+1;b<10;b++){
  if(b===a+1||!(T[a]>>b&1))A[a]|=1<<b;else A[b]|=1<<a;
 }
 return A;
}
function paths(T){
 const N=1<<T.length, F=N-1, dp=Array.from({length:N},()=>Array(T.length).fill(0));
 let ans=0,check=0;
 for(let i=0;i<T.length;i++)dp[1<<i][i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<T.length;i++)if(dp[s][i])
 for(let b=T[i]&~s;b;b&=b-1){let p=b&-b;dp[s|p][31-Math.clz32(p)]+=dp[s][i];}
 ans=dp[F].reduce((a,b)=>a+b,0);
 function walk(a,s){if(s===F){check++;return;}for(let b=T[a]&~s;b;b&=b-1){let p=b&-b;walk(31-Math.clz32(p),s|p);}}
 for(let i=0;i<T.length;i++)walk(i,1<<i);
 if(check!==ans)throw Error('path count');return ans;
}
const tree=[1,[4,[5,76,556],[7,284,668]],[2,[5,[4,202,410],[7,298,682]],[6,[4,806,918],[7,326,710]]]];
function query(x,t){return Array.isArray(t)?query(x,t[1+(x>>t[0]&1)]):t;}
function verifyBoard(){
 const M=labs.get('0,0,0,0,0').filter(x=>x%2===0),H=[],scores=new Set();
 for(let x of M){if(query(x,tree)!==x)throw Error('decision tree');const A=board(x),B=complement(A);
  scores.add(A.map(y=>y.toString(2).replace(/0/g,'').length).join(','));
  H.push([x,paths(A),paths(B)]);
 }
 if(scores.size!==1||new Set(H.map(([,a,b])=>[a,b].sort((a,b)=>a-b).join(','))).size!==12)throw Error('literal witness');
 return H;
}

function blocks(k,depth,budget){
 const X=labs.get('0,0,0,0,0'),A=X.filter(x=>!(x&1));
 let Z=A.map(x=>BigInt(x));for(let i=1;i<k;i++)Z=Z.flatMap(x=>X.map(y=>x|(BigInt(y)<<BigInt(10*i))));
 const all=(1n<<BigInt(Z.length))-1n, labels=[];
 const qm=new Map();
 for(let a=0;a<10*k;a++)for(let b=a+1;b<10*k;b++){
  const pattern=Z.map(x=>((x>>BigInt(a)^x>>BigInt(b))&1n)?'1':'0').reverse().join('');
  const t=BigInt('0b'+pattern),key=t<(all^t)?t:all^t;
  if(key&&!qm.has(key))qm.set(key,[a,b]);
 }
 const P=[...qm.keys()], H=['0000','0001','0010','0011','0100','0101','0110','0111','1000','1001','1010','1011','1100','1101','1110','1111'].map(x=>x.replace(/0/g,'').length);
 function count(v){const s=v.toString(16);let n=0;for(let i=0;i<s.length;i++){const a=s.charCodeAt(i);n+=H[a<58?a-48:a-87];}return n;}
 const memo=new Map();let visited=0;
 function go(U,d,v){
   if(v<=1)return [];
   if(!d||v>2**d)return null;
   if(++visited>budget)throw Error('budget');
   const old=memo.get(U);if(old!==undefined&&old>=d)return null;
   const used=new Set(), good=[], cap=2**(d-1);
   for(let q of P){let a=U&q,b=U^a;if(!a||!b)continue;const id=a<b?a:b;if(used.has(id))continue;used.add(id);
    let x=count(a);if(x>cap||v-x>cap)continue;
    if(x>v-x){[a,b]=[b,a];x=v-x;}
    good.push([q,a,b,x]);
   }
   good.sort((a,b)=>b[3]-a[3]);
   for(const [q,a,b,x] of good){const B=go(b,d-1,v-x);if(B===null)continue;const A=go(a,d-1,x);if(A!==null)return [q,Boolean(a&q),A,B];}
   memo.set(U,d);return null;
 }
 function verify(node,U,d){if(!node.length){if(count(U)!==1)throw Error('non-singleton leaf');return 1;}if(d<=0)throw Error('depth');const [q,first,A,B]=node;if(!qm.has(q))throw Error('noncovariance test');const V=first?(U&q):(U&~q);return verify(A,V,d-1)+verify(B,U^V,d-1);}
 const ans=go(all,depth,Z.length);return {visited,found:!!ans,leaves:ans?verify(ans,all,depth):0,allowed:Z.length};
}

const census=all(), feasibility=diffCheck(), witness=verifyBoard(), two=blocks(2,9,20000), three=blocks(3,13,20000);
if(census.n!==291||feasibility!==297984||census.tab['14:5:4']!==20||census.tab['8:4:3']!==30||witness.length!==12||two.leaves!==288||three.leaves!==6912)throw Error('census mismatch');
const extra=optimal(labs.get('-2,-2,0,2,2'),[...pairs,...single]);
if(extra.fixed!==3||extra.adaptive!==3)throw Error('score-channel comparison');
console.log(JSON.stringify({census,feasibility,witness,two,three,extra},null,2));
