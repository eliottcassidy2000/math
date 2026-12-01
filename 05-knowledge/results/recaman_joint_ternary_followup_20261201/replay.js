function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

function check(x){if(!x)throw Error("failed assertion");}
function add(A,u,v){A[u]|=1<<v;}
function flip(A,u,v){A[u]^=1<<v;A[v]^=1<<u;}
function core(k){
 let A=Array(k+3).fill(0),x=k,y=k+1,z=k+2;
 for(let u=0;u<k;u++){
  for(let v=u+1;v<k;v++)add(A,u,v);
  add(A,u,y); add(A,x,u); add(A,z,u);
 }
 add(A,y,x);add(A,y,z);add(A,z,x);
 return A;
}
const ts=[];
for(let k=2;k<=8;k++){
 const A=core(k),H=h(A),n=A.length;
 const T=A.map(x=>x|(1<<n)|(1<<(n+1))).concat([1<<(n+1),0]);
 const states=[];
 for(let m=0;m<4;m++){
  let V=T.slice();if(m&1)flip(V,k-1,n+1);if(m&2)flip(V,k+1,n+1);states.push(h(V));
 }
 check(H===3*2**k-1&&String(states)===String([H,3*H+2,3*H+4,(9*H+7)/2]));ts.push(states);
}
const fr=[
 [3,[2,4,1]], [5,[2,4,9,3]], [13,[10,4,9,18,7]], [31,[22,32,10,51,38,5]],
 [163,[196,117,16,119,129,149,52,78]], [5231,[16,533,769,231,204,407,423,519,155,377]],
 [5501,[838,956,976,293,969,341,522,361,64,424]], [21863,[1584,129,1259,179,1766,642,1067,577,255,334,938]]
];
const lens=new Map(fr.map(([N,A])=>{check(h(A)===N);return [N,A.length];}));
const targets=[[852653,[163,5231]],[852655,[5,31,5501]],[852657,[3,13,21863]]];
for(const [N,F] of targets) check(F.reduce((a,b)=>a*b,1)===N);
let a=0,seen=new Map([[0,0]]),ladder=[],succ=[];
const blocked=[246745,246739,246733,246611,246617,246623,246709,246703,246697,246691,246685,246679,246673,246667,246641,246647];
for(let n=1;n<=852656;n++){
 let d=a-n;a=d>=0&&!seen.has(d)?d:a+n;
 if(n===246755){
  check(a===852656);
  for(let r=0;r<=16;r++){check(!seen.has(605900-r));check(seen.get(359143-3*r)===blocked[r]);}
 }
 if(a===852656)succ.push(n);
 if(n>=246755&&n<=246787&&n%2){
  check(a===852656+(n-246755)/2&&!seen.has(a));ladder.push([n,a]);
 }
 if(n===246789)check(a===359095);
 if(!seen.has(a))seen.set(a,n);
}
check(String(succ)==="246755"&&!seen.has(852655));
console.log({tuples:ts, targets:targets.map(([N,F])=>[N,F.reduce((a,f)=>a+lens.get(f),0)]),ladder});
