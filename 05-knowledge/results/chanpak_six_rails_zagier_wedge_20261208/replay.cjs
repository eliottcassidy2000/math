function prof(rows){let n=rows.length,F=(1<<n)-1,E=new Int32Array((F+1)*n),S=new Int32Array(E.length),H=new Int32Array(F+1),R=new Int32Array(n),D=new Int32Array(n*n);H[0]=1;
for(let a=1;a<=F;a++)for(let x=a;x;x&=x-1){let z=x&-x,i=31-Math.clz32(z),b=a^z,e=0,s=0;if(!b){e=s=1;}else for(let y=b;y;y&=y-1){let w=y&-y,j=31-Math.clz32(w);if(rows[i]&w)s+=S[b*n+j];else e+=E[b*n+j];}E[a*n+i]=e;S[a*n+i]=s;H[a]+=e;}
for(let a=1;a<=F;a++){let b=F^a;for(let x=a;x;x&=x-1){let i=31-Math.clz32(x&-x);R[i]+=S[a*n+i]*H[b];if(E[a*n+i])for(let y=b;y;y&=y-1){let j=31-Math.clz32(y&-y);D[i*n+j]+=E[a*n+i]*S[b*n+j];}}}return [H[F],R,D];}
function profile(H,R,D,m){let n=R.length,A=H,B=0;for(let x=m;x;x&=x-1){let i=31-Math.clz32(x&-x);B+=R[i];for(let y=m;y;y&=y-1){let j=31-Math.clz32(y&-y);A-=D[i*n+j];}}return [A,B];}
function expand(rows,m,k){let n=rows.length,z=n+k;return [...rows.map((r,i)=>r+(((1<<(k+1))-1)<<n)-((m>>i&1)<<z)),...Array.from({length:k},(_,i)=>((1<<(z+1))-1)^((1<<(n+i+1))-1)),m];}
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
const f={"p-":{"n":4,"b":[10,12,9,0],"m":9,"H":3,"Q":9},"p+":{"n":6,"b":[58,60,57,16,32,8],"m":24,"H":9,"Q":18},"7p":{"n":7,"b":[6,4,8,19,39,79,31],"m":6,"H":29,"Q":63},"7p-":{"n":7,"b":[30,4,8,18,38,79,31],"m":6,"H":29,"Q":63},"7p+":{"n":7,"b":[102,4,8,19,39,78,30],"m":6,"H":57,"Q":126},"p":{"n":8,"b":[154,212,249,178,32,67,153,48],"m":42,"H":193,"Q":1152}};
for(let [key,A,B,shift] of [["p-",-1,9,1],["p+",3,18,0],["7p-",5,63,1],["7p",7,63,1],["7p+",9,126,0]]){
 let r=f[key];check(profile(...prof(r.b),r.m),[A,B]);for(let k=1;k<=3;k++)check(prof(expand(r.b,r.m,k+shift))[0],A+B*2**(k+shift));
}
check(prof([2,4,9,3])[0]*prof([10,12,9,16,39,15])[0],135);
check(prof(expand(f["p+"].b,24,0))[0],15);
for(let mask=0;mask<4;mask++){let b=f["7p-"].b.slice();for(let j=0;j<2;j++)if(mask>>j&1){b[0]^=1<<(j+3);b[j+3]^=1;}check(profile(...prof(b),6),[[5,63],[9,89],[3,60],[7,63]][mask]);}
function wed(m){let h=(m-1)/2,W=Array(h+1).fill(0),D=W.slice(),L=W.slice();for(let a=1;a<=h;a++)for(let b=a;b<=h;b++){let t=a*b%m;t=Math.min(t,m-t);W[t]++;if(a===b)D[t]++;}
 for(let a=1;a<m;a++)for(let b=1;b<m;b++){let t=a*b%m;if(t<=h)L[t]++;}
 for(let t=1;t<=h;t++)check(W[t],(L[t]+2*D[t])/4);
 return W.slice(1).reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{});
}
console.log([7,11,13,19,21,37].map(wed));console.log("verified the five new lanes and the two-switch square");