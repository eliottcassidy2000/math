function test(d,s,q,p,horizon){
const m=3**d,n=2*m/3,L=3*n,pos=new Int32Array(m),o=new Int32Array(L).fill(-1),r=new Int32Array(n);
let x=1;for(let i=0;i<n;i++){x=(x+(x%2)*m)/2;pos[x]=i;r[i]=x;}
x=1;for(let k=0;k<L;k++){if(x%9===4||x%9===7)o[k]=pos[(x-1)/3];x=(x+(x%2)*3*m)/2;}
const visits=(a,c,fn)=>{let lo=Infinity,hi=-Infinity;for(const x of a){lo=Math.min(lo,x);hi=Math.max(hi,x);}
let z=1e8;for(let k=-(Math.floor((hi-lo)/c)+4);k<L;k++){const j=o[(k+L)%L];const delta=j<0?1e8:a[j];fn(k,j,z,delta);z=Math.min(z,delta)+c;}};
function step(a,c){let b=new Int32Array(n).fill(-1e8);
visits(a,c,(k,j,z,delta)=>{if(k>=0)b[k%n]=Math.max(b[k%n],Math.min(z,delta)+c);});return b;}
let V=new Int32Array(n),P=new Int32Array(n).fill(-1e8),W;
for(let h=0;h<=s+q;h++){if(h===s)W=V.slice();if(h===s+q){if(!V.every((v,i)=>v===W[i]+p))throw Error('period');break;}if(h>=s)for(let i=0;i<n;i++)P[i]=Math.max(P[i],q*V[i]-(h-s)*p);V=step(V,1);}
let it=0;while(true){const B=step(P,q).map(x=>x-p);if(B.every((v,i)=>v===P[i]))break;P=B;if(++it>1e3)throw Error('stop');}
let E=Array.from({length:n},()=>[]), choices=[];
visits(P,q,(k,j,z,delta)=>{if(delta<z)choices=[];if(j>=0&&delta<=z)choices.push({j,k});if(k>=0&&Math.min(z,delta)+q===P[k%n]+p)for(const y of choices)E[k%n].push([y.j,k-y.k+1,k]);});
let a=Array(n).fill(1),counts=[];
for(let h=1;h<=horizon;h++){const b=E.map(es=>es.reduce((z,[j])=>z+a[j],0));counts.push([Math.max(...b),b.reduce((s,x)=>s+x,0),b.every((v,i)=>v===a[i])]);a=b;}
return {d,n,E,r:[...r],q,p,it,counts,P:[...P]};}
const assert = (x,s) => { if(!x) throw Error(s); };
const a = test(7,12,19,44,6), {E,n,r}=a;
assert(a.counts[5][2] && a.counts[5][0]===2 && a.counts[5][1]===1594, "branch census");
// Replay Bellman-tight arcs independently by listing all potentially minimizing gaps.
const M=3**7, pos=new Map(r.map((x,i)=>[x,i]));
for(let i=0;i<n;i++){
  const checks=[];
  for(let j=0;j<3;j++){
    let u=r[i]+j*M, list=[], min=Infinity;
    for(let e=1;e<=13;e++){
      u=2*u%(3*M);
      if(u%9!==4 && u%9!==7) continue;
      const k=pos.get((u-1)/3), w=19*e+a.P[k];
      if(w<min){min=w;list=[];}
      if(w===min)list.push(k+":"+e);
    }
    assert(min<=a.P[i]+44,"fixed point");
    if(min===a.P[i]+44) checks.push(...list);
  }
  assert(checks.sort().join()===E[i].map(([k,e])=>k+":"+e).sort().join(),"independent edges");
}
const cycles=new Map(), values=new Set();
let maxPrefix=0, bound=0n, den=0n, num=0n, count=0;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function walk(i, word, visited, root){
  if(!visited.has(i)){
    const next=new Map(visited);
    next.set(i,word.length);
    for(const [j,e] of E[i])walk(j,[...word,[i,e]],next,root);
    return;
  }
  const t=visited.get(i), cycle=word.slice(t), k=cycle.length;
  cycles.set(Math.min(...cycle.map(x=>x[0])),k);
  maxPrefix=Math.max(maxPrefix,t);
  const sum=cycle.reduce((s,[_,e])=>s+e,0);
  assert(sum===44 && k===19,"cycle");
  let A=0n,B=(1n<<BigInt(sum))-3n**BigInt(k);
  cycle.forEach(([_,e],i)=>A=(A<<BigInt(e))+3n**BigInt(i));
  for(let j=t-1;j>=0;j--){
    A=3n*A+B;
    B<<=BigInt(word[j][1]);
  }
  const g=gcd(A,B);A/=g;B/=g;
  assert(B>1n && B%3n!==0n && (A-B*BigInt(r[root]))%BigInt(M)===0n,"rational template");
  if(B>den)den=B;if(A>num)num=A;
  values.add(A+"/"+B);count++;
}
for(let i=0;i<n;i++)walk(i,[],new Map(),i);
bound=num>den?num:den;
assert(cycles.size===1 && maxPrefix===13 && values.size===1594 && count===1594,"templates");
assert(bound===18888217962731039358976n,"height bound");
console.log({prefixCounts:a.counts,cycles:[...cycles],count,maxPrefix,den:String(den),num:String(num),height:String(bound)});
