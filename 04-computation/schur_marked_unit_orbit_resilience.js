// Node.js. Verify full Schur edge inventory, only check subsets of size 3..6.
function bank(p,h,k,g){
 const H=new Set;for(let x=1;!H.has(x);x=2*x%p)H.add(x);
 if(H.size!==h||(p-1)!==h*k)throw Error("wrong order");
 const I=new Int16Array(p).fill(-1);
 for(let j=0,u=1;j<k;j++,u=u*g%p)for(const x of H){
  const z=x*u%p;if(I[z]>=0)throw Error("reused coset");I[z]=j;
 }
 const edges=new Set,T=Array.from({length:k},()=>new Set());
 for(let x=2;x<p;x++){
  const a=I[x],b=I[(1-x+p)%p];
  if(!a||!b||a===b)continue;
  for(let j=0;j<k;j++){
   const v=[j,(j+a)%k,(j+b)%k],m=v.reduce((m,i)=>m|(1<<i),0);
   edges.add(m);for(const i of v)T[i].add(m^(1<<i));
  }
 }
 const bad=[],paired4=[];
 for(const s of [3,4,5,6]){
  let n=0;
  function test(f,j,r){
   if(!r){
    let rem=f;
    while(rem){
     const a=31-Math.clz32(rem&-rem);rem^=1<<a;
     for(const e of T[a])if((e&rem)===e&&(s<6||edges.has(f^(e|(1<<a)))))return;
    }
    n++;
    if(s===4&&(f>>>(k/2))===(f&((1<<(k/2))-1)))paired4.push(f&((1<<(k/2))-1));
    return;
   }
   for(let a=j;a<=k-r;a++)test(f|(1<<a),a+1,r-1);
  }
  test(0,0,s);bad.push(n);
 }
 const cycle=Array.from({length:9},(_,i)=>(1<<i)|(1<<((i+4)%9))).sort((a,b)=>a-b);
 if(p===127&&paired4.sort((a,b)=>a-b).join()!==cycle.join())throw Error("wrong paired obstruction");
 return [edges.size,...bad];
}
const cases=[[31,5,6,3,[20,0,0,0,0]],[73,9,8,5,[56,0,0,0,0]],
 [127,7,18,3,[612,204,27,0,0]],[337,21,16,5,[544,16,0,0,0]],[601,25,24,7,[1968,56,0,0,0]]];
for(const [p,h,k,g,expected] of cases){
 const got=bank(p,h,k,g);
 if(got.join()!==expected.join())throw Error(p+" "+got);
}
