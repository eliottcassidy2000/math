// node replay.cjs
function need(x,s){if(!x)throw Error(s)}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const mod=(a,n)=>((a%n)+n)%n;
function orbits(n) {
 const ids=new Int32Array(n).fill(-1), reps=[];
 for(let a=1;a<n;a++)if(ids[a]===-1&&gcd(a,n)===1){
  let b=a; const i=reps.length;reps.push(a);
  do {ids[b]=i;b=2*b%n;}while(b!==a);
 }
 return [ids,reps];
}
const coeff=(a,p,d)=>{let n=0;while(n<d&&n*a%d!==1%d)n++;return n};
function test(p,D,T,J) {
 const P=p**T,M=P*D, [ids,reps]=orbits(M);
 const pids=orbits(p)[0];
 const label=(a,b)=>{const x=mod(a,P);const k=mod((b-x)*coeff(P,p,D),D);return ids[x+P*k]};
 const banks=[null,new Set(),new Set()];
 for(const z of reps){
  const a=z%P,b=z%D,v=pids[a%p],w=pids[mod(-a,p)];
  need(v!==w,'trace sign fixed');
  const r=v<w?1:2, N=p**(J+r);
  const x=a,y=mod((p**r-1)*a,N), wD=b*((D+1)/2)%D;
  need(gcd(x,N)===1&&gcd(y,N)===1&&gcd(wD,D)===1,'unit');
  need((x+y)%N===((p**r)*a)%N&&(2*wD)%D===b,'CRT Schur identity');
  for(const l of [label(x,wD),label(y,wD)]){
   need(l>=0&&!banks[r].has(l),'duplicate orbit');banks[r].add(l);
  }
 }
 need(banks[1].size===reps.length&&banks[2].size===reps.length,'uncovered orbit');
 return [p,D,T,J,reps.length];
}
console.log(JSON.stringify([[7,1,1,1],[73,1,1,2],[7,127,2,2],[127,7,1,1],[7,127*23,2,3],[71,239,1,2],[3511,1,2,2]].map(a=>test(...a))));
