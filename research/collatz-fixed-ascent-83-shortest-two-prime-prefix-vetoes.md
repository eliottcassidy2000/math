# Actual early prefix cutoffs for the two late length-83 tapes

The [low-digit gates](https://github.com/eliottcassidy2000/math/blob/33264cc1133e789b3b7c26f5857b93e571406dbe/research/collatz-length83-late-pell-vetoes-two-coordinate-prefix-gates.md) can reject whole subtrees, not just completed tapes. On the two residual tapes of the [fixed (32,32) ascent](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), here are the exact shortest prefix depths for the stated relaxation. A prefix includes the fresh first even inverse. Enumerate every suffix that satisfies the required odd count (or every final count meeting the slope threshold), the exact existing 2-adic square guard, and both single-prime gates at 82241 and 139969. Ignore other prime vetoes and any cross-prime compatibility beyond the common marks already in both gates. Depths where some suffix passes get a witness in the table, but the witnesses are not full tape certificates.

| tape | final odd count | shortest pruning prefix | accepting suffix at previous depth |
|---|---|---:|---|
| first | 54 | 78 | 001011 |
| second | 54 | 78 | 101011 |
| first | all possible | 80 | 0000 |
| second | all possible | 79 | 01011 |

For example the first tape has ten suffixes with final count 54 at depth 78; just one passes the dyadic guard, and it fails 82241. At depth 77 the count is twenty, two pass the dyadic guard, and one passes both gates. The second tape at depth 78 has five suffixes; one clears the dyadic guard and 82241 but none clears 139969. Descendant prefixes cannot restore a suffix eliminated by an ancestor; an accepting suffix at the previous depth proves minimality for this relaxation.

At width 83 the final slope condition is (27\cdot2^{83}<16\cdot3^h), exactly (h\ge53). Both gates see a carry already integral mod (3^{23}); the tested prefixes have fifty or more odd steps, so the suffix steps leave this pin valid. The old dyadic guard checks all distinct rung types by testing from (k=7) up to the first (3k-4\ge v_2(c_o)+3), after which the valuation and the unit modulo 8 are stationary. There is no new overall length bound or integer witness here.

~~~js

const v_mod=(v,n)=>(v%n+n)%n;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("v_inv");return v_mod(u,m);};
const D=16n,A=27n,R=2944409909n,J=3n**20n,P=14755320499n,K=92064214136n,E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function make(p,d,t){
 let q=3**(t+1), bucket=Array.from({length:q},()=>[]), pairs=E.flatMap(e=>S.filter(s=>(e-s)%2===0).map(s=>[e,s]));
 let D1=g(N,d),D2=g(131072,d), d3=2*3**t, eff=g(d,d3); 
 let orbit=[],a=1,b=1,u=1,v=1;
 for(let e=0;e<d3;e++){orbit.push(v*v%q);[u,v]=[(5*u+12*v)%q,(2*u+5*v)%q];}
 if (u!==1||v!==1)throw Error('3 period');
 // Exponents must agree modulo 2 as well as the public marks. Group by p-phase and enumerate each possible q-phase.
 let by=Array.from({length:eff},()=>[]);
 orbit.forEach((x,e)=>by[e%eff].push(x));
 for(let j=0;j<eff;j++)by[j]=[...new Set(by[j])];
 let phase=0;
 for(let e=0;e<d;e++){
 if(pairs.some(([r,s])=>(e-r)%D1===0&&(e-s)%D2===0)){
   phase++;for(let x of by[e%eff])bucket[x].push([e,b*b%p]);
 }
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error('p period');
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,d,q,t,bucket,phase,eff,D1,D2,sq};
}
function check(BK,L,h,c){
 let H=3n**BigInt(h), ca=A*(2n**BigInt(L)+H),co=c-7n*H;
 let w=ca*R+D*co; if(w%(A*J))throw Error('unpinned');const q=BigInt(BK.q);
 let z=v_mod(-w/(A*J)*v_inv(ca/A,q),q);
 let x=Number(v_mod(((P*R-K)/J+P*z)*v_inv(8n,q),q)), p=BigInt(BK.p);
 let F=H*D*P,u=Number(v_mod(F*8n*J*ca,p)),v=Number(v_mod(F*(ca*K+D*co*P),p));
 return [x,BK.bucket[x].map(([e,y])=>[e,(u*y+v)%BK.p]),BK.bucket[x].some(([e,y])=>BK.sq[(u*y+v)%BK.p])];
}

const rr=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];

const B1=make(82241,82242,3),B2=make(139969,139968,7);
const pow3=Array.from({length:90},(_,i)=>3n**BigInt(i));
function dyad(L,h,c){
 const H=pow3[h],ca=27n*(2n**BigInt(L)+H),co=c-7n*H;
 if(!co)throw Error("zero");let v=0;for(let a=co;!(a&1n);a>>=1n)v++;
 for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){
  let t=3*k-4,N=t+3;
  let z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z)return true;
  let s=0;while(!(z&1n)){s++;z>>=1n;}if(!(s%2)&&(z*H&((1n<<BigInt(Math.min(3,N-s)))-1n))===1n)return true;
 }return false;
}
function prefixes(w,rmax,fixed){
 let out=[];
 for(let r=0;r<=rmax;r++){
 let j=83-r,h=0,c=-14n;
 for(let i=1;i<j;i++){c*=2n;if(w[i]==="1")c-=pow3[h++];}
 let counts=[0,0,0,0], example=null;
 function dfs(r,h,c,ws){
  if((fixed&&(h>54||h+r<54))||h+r<53)return;
  if(!r){counts[0]++;if(!dyad(83,h,c))return;counts[1]++;
    if(!check(B1,83,h,c)[2])return;counts[2]++;
    if(check(B2,83,h,c)[2]){counts[3]++;example??=ws;}return;
  }
  dfs(r-1,h,2n*c,ws+"0");dfs(r-1,h+1,2n*c-pow3[h],ws+"1");
 }
 dfs(r,h,c,"");out.push([r,h,counts,example]);if(example)break;
 }
 return out;
}
console.log(JSON.stringify(rr.map(x=>[prefixes(x.t[4],13,true),prefixes(x.t[4],13,false)])));
~~~
