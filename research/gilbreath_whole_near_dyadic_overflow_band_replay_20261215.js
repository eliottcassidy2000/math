// Run with node. Prime replay is just parity, not a Gilbreath hypothesis.
const N=1000000, composite=new Uint8Array(N), ps=[];
for(let i=2;i<N;i++) if(!composite[i]) {ps.push(i);if(i*i<N)for(let j=i*i;j<N;j+=i)composite[j]=1;}
const rows=60000,cs=[4,9,13,16,17],out=Object.fromEntries(cs.map(c=>[c,[0,0,0]]));
let h=BigInt("0b"+ps.slice(2,rows+40).map((p,i)=>String(((p-ps[i+1])/2)%2)).reverse().join(""));
for(let r=0;r<rows;r++){
 for(const c of cs){
 const all=(1n<<BigInt(c+1))-1n,w=h&all,pin=1n|(1n<<BigInt(c));
 if(w===1n)out[c][0]++;
 if(w===1n||w===(all^1n))out[c][1]++;
 if(w===pin||w===(all^pin))out[c][2]++;
 }h^=h>>1n;
}
let edge=0, transform=0;
for(let c=2;c<=16;c++)for(let b=0;b<=2**c;b+=2){
 let x=b;for(let d=c;d>=2;d--)x=Math.abs(2**(d-1)-x);
 if((1^(x/2))!==((b/2)%2))throw Error("edge parity"); edge++;
}
for(let c=2;c<=40;c++)for(let l=0;l<2;l++)for(let r=0;r<2;r++){
 const a=Array.from({length:c+1},(_,i)=>1^(i===0?l:0)^(i===c?r:0));
 const h=a.map((_,i)=>a.slice(0,i+1).reduce((z,v,j)=>z^(((i&j)===j)?v:0),0));
 if(h.some((x,i)=>x!==((i===0?1:0)^l^(i===c?r:0))))throw Error("Pascal");
 transform++;
}
console.log({out,edge,transform});
