// Diagnostic only: gauge-fixed Gaussian link field, NOT nonabelian Wilson theory.

function grid(n,d=4){return Array.from({length:n**d},(_,i)=>{let x=[];for(let j=0;j<d;j++){x.push(i%n);i=Math.floor(i/n)}return x})}
const mod=(x,n)=>(x%n+n)%n;
const index=(x,n)=>x.reduceRight((a,v)=>a*n+mod(v,n),0);
const disp=(x,y,n)=>x.map((v,i)=>mod(v-y[i],n));
function cholSolve(A,b){
 const n=b.length,L=Array.from({length:n},()=>new Float64Array(n));
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=A[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(!(v>0))throw Error("not positive definite "+v);L[i][j]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}
 const y=new Float64Array(n),x=new Float64Array(n);
 for(let i=0;i<n;i++){let v=b[i];for(let j=0;j<i;j++)v-=L[i][j]*y[j];y[i]=v/L[i][i]}
 for(let i=n-1;i>=0;i--){let v=y[i];for(let j=i+1;j<n;j++)v-=L[j][i]*x[j];x[i]=v/L[i][i]}
 let err=0;for(let i=0;i<n;i++){let v=-b[i];for(let j=0;j<n;j++)v+=A[i][j]*x[j];err=Math.max(err,Math.abs(v))}
 if(err>1e-8)throw Error("solve residual "+err);
 return x
}
const dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0);
function coarseSpectrum(N,axis,mass){
 const M=N/2,ks=grid(M),bits=grid(2),vals=new Float64Array(M**4),trig=Array.from({length:N},(_,k)=>4*Math.sin(Math.PI*k/N)**2);
 for(let i=0;i<ks.length;i++){const q=ks[i];let v=0;for(const b of bits){let k=q.map((x,d)=>x+M*b[d]),lam=mass*mass+k.reduce((s,u)=>s+trig[u],0);
 if(lam===0)continue;
 v+=(4-trig[k[axis]])/lam;}vals[i]=v/16;if(!(vals[i]>0))throw Error("degenerate coarse spectrum")}
 return {M,ks,vals}
}
function kernel(spec,inverse){
 const {M,ks,vals}=spec,cache=new Map(),cos=Array.from({length:M},(_,i)=>Math.cos(2*Math.PI*i/M));
 return d=>{let k=index(d,M); if(cache.has(k))return cache.get(k); let s=0;
 for(let i=0;i<ks.length;i++){const q=ks[i];s+=cos[mod(dot(q,d),M)]*(inverse?1/vals[i]:vals[i])}
 const v=s/ks.length;cache.set(k,v);return v}
}
function evaluate(N,n,origin,mass=0,validate=false) {
 const M=N/2,ns=2*n,inside=x=>x.every((v,d)=>mod(v-origin[d],N)<ns),
 coarse=grid(M),fine=grid(ns).map(x=>x.map((v,d)=>mod(v+origin[d],N))),
 coarsePath=(y,axis)=>[y.map(v=>2*v),y.map((v,d)=>mod(2*v+(d===axis?1:0),N))];
 const zero=[0,0,0,0],e0=[1,0,0,0],e1=[0,1,0,0];
 const support=[[{y:zero,c:1},{y:e1,c:-1}],[{y:e0,c:1},{y:zero,c:-1}]];
 let vc=0,vf=0,vp=0,axisDetails=[];
 const fLookup=new Map(fine.map((x,i)=>[index(x,N),i]));
 let Q=Array.from({length:fine.length},()=>new Float64Array(fine.length));
 for(let i=0;i<fine.length;i++){Q[i][i]=8+mass*mass;for(let d=0;d<4;d++)for(const step of [-1,1]){let v=fine[i].map((x,j)=>x+(j===d?step:0)),j=fLookup.get(index(v,N));if(j!==undefined)Q[i][j]-=1}}
 const one=new Float64Array(fine.length).fill(1);
 const Qo=mass===0?cholSolve(Q,one):null;
 for(let axis=0;axis<2;axis++){
 const spec=coarseSpectrum(N,axis,mass),C=kernel(spec,false),K=kernel(spec,true);
 const I=coarse.filter(y=>coarsePath(y,axis).some(inside)),lookup=new Map(I.map((y,j)=>[index(y,M),j]));
 const w=new Float64Array(I.length),z=new Float64Array(fine.length);
 for(const {y,c} of support[axis]){let j=lookup.get(index(y,M));if(j!==undefined)w[j]+=c;
  for(const x of coarsePath(y,axis)){let j=fLookup.get(index(x,N));if(j!==undefined)z[j]+=c;}}
 const A=I.map(x=>Float64Array.from(I.map(y=>K(disp(x,y,M)))));
 const cvar=dot(w,cholSolve(A,w));const fsolve=cholSolve(Q,z);
 let fvar=dot(z,fsolve);if(Qo)fvar-=dot(z,Qo)**2/dot(one,Qo);
 let pvar=0;for(const a of support[axis])for(const b of support[axis])pvar+=a.c*b.c*C(disp(a.y,b.y,M));
 if(validate){
 // independent dense conditional covariance via direct covariance Schur complement
 const E=coarse.filter(y=>!lookup.has(index(y,M)));let cov=E.map(x=>Float64Array.from(E.map(y=>C(disp(x,y,M)))));
 let b=Float64Array.from(E.map(x=>support[axis].reduce((v,y)=>v+y.c*C(disp(x,y.y,M)),0)));
 let cc=pvar-dot(b,cholSolve(cov,b));if(Math.abs(cc-cvar)>1e-8)throw Error("coarse Schur mismatch "+cc+" "+cvar);
 // independent direct fine covariance using full Fourier sum; fixture only
 const fs={M:N,ks:grid(N),vals:Float64Array.from(grid(N).map(k=>{let l=k.reduce((s,u)=>s+4*Math.sin(Math.PI*u/N)**2,0)+mass*mass;return l===0?0:1/l}))},CF=kernel(fs,false);
 const EF=fs.ks.filter(x=>!inside(x)),sf=support[axis].flatMap(({y,c})=>coarsePath(y,axis).map(x=>({x,c})));
 let af=EF.map(x=>Float64Array.from(EF.map(y=>CF(disp(x,y,N)))));
 let bf=Float64Array.from(EF.map(x=>sf.reduce((v,y)=>v+y.c*CF(disp(x,y.x,N)),0)));
 let ff=sf.reduce((s,a)=>s+sf.reduce((r,b)=>r+a.c*b.c*CF(disp(a.x,b.x,N)),0),0);
 let cf=ff-dot(bf,cholSolve(af,bf));if(Math.abs(cf-fvar)>1e-8||Math.abs(ff-pvar)>1e-8)throw Error("fine Schur mismatch "+cf+" "+fvar);
 }
 vc+=cvar;vf+=fvar;vp+=pvar;axisDetails.push({axis,touched:I.length,cvar,fvar,pvar});
 }
 if(!(vp>=vc-1e-9&&vc>=vf-1e-9&&vf>=-1e-9))throw Error("nested conditional variances violated");
 let leakLinear=(vc-vf)/vc, a=vp-vc,r=vc-vf,leakQuadratic=(4*a*r+2*r*r)/(4*a*vc+2*vc*vc);
 return {N,n,origin,mass,vp,vc,vf,leakLinear,leakQuadratic,axisDetails,validate}
}

const fixtures = [
 evaluate(4,1,[2,0,0,0],0,true),
 evaluate(4,1,[1,1,0,0],0.1,true),
 evaluate(16,2,[2,0,0,0]),
 evaluate(16,2,[1,0,0,0]),
 evaluate(16,2,[1,1,0,0]),
 evaluate(20,2,[2,0,0,0]),
 evaluate(24,2,[2,0,0,0]),
 evaluate(16,2,[2,0,0,0],0.1),
];
console.log(JSON.stringify(fixtures,null,2));
