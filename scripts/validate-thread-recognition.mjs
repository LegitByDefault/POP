import assert from 'node:assert/strict';
import * as THREE from 'three';
import { detectThreadCandidates } from '../src/physics/threadRecognition.ts';

function makeThreadedSurface({ gender='male', handedness='right', threaded=true, rotation=null }={}) {
  const axialCount=2048, angularCount=128, length=2.4, pitch=.08;
  const threadStart=-.75, threadEnd=.75, baseRadius=.225, amplitude=.018;
  const positions=[], indices=[];
  for(let i=0;i<=axialCount;i++){
    const z=-length/2+(i/axialCount)*length;
    const ramp=threaded?Math.max(0,Math.min(1,(z-threadStart)/(.12),(threadEnd-z)/(.12))):0;
    for(let j=0;j<=angularCount;j++){
      const theta=j/angularCount*Math.PI*2;
      const wave=Math.cos(2*Math.PI*(z/pitch+(handedness==='right'?-1:1)*theta/(Math.PI*2)));
      const radius=baseRadius+amplitude*ramp*wave;
      positions.push(radius*Math.cos(theta),radius*Math.sin(theta),z);
    }
  }
  const row=angularCount+1;
  for(let i=0;i<axialCount;i++)for(let j=0;j<angularCount;j++){
    const a=i*row+j,b=(i+1)*row+j,c=a+1,d=b+1;
    if(gender==='male')indices.push(a,c,b,c,d,b);
    else indices.push(a,b,c,c,b,d);
  }
  const geometry=new THREE.BufferGeometry();
  geometry.setAttribute('position',new THREE.Float32BufferAttribute(positions,3));
  geometry.setIndex(indices);
  const mesh=new THREE.Mesh(geometry,new THREE.MeshBasicMaterial());
  if(rotation)mesh.quaternion.copy(rotation);
  const root=new THREE.Group();root.add(mesh);root.updateMatrixWorld(true);
  return root;
}

function checkThread(gender, handedness, rotation=null) {
  const root=makeThreadedSurface({gender,handedness,rotation});
  const candidates=detectThreadCandidates(root);
  assert.equal(candidates.length,1,gender+' surface should produce exactly one thread candidate; got '+candidates.length);
  const candidate=candidates[0];
  assert.equal(candidate.gender,gender,'face-normal direction should identify '+gender+' thread');
  assert.equal(candidate.handedness,handedness,'angular phase shift should identify '+handedness+'-hand rotation');
  assert.ok(candidate.confidence>=.55,'candidate confidence must clear automatic-pairing threshold: '+candidate.confidence);
  assert.ok(Math.abs(candidate.pitch-.08)/.08<.12,'pitch should be recovered within 12%; got '+candidate.pitch);
  assert.ok(candidate.turns>=2.5&&candidate.turns<=30,'detected band should contain a plausible number of turns: '+candidate.turns);
  if(rotation){
    const expected=new THREE.Vector3(0,0,1).applyQuaternion(rotation).normalize();
    const actual=new THREE.Vector3(candidate.axisDirection.x,candidate.axisDirection.y,candidate.axisDirection.z);
    assert.ok(Math.abs(expected.dot(actual))>.995,'principal thread axis should survive arbitrary model rotation');
  }
}

checkThread('male','right');
checkThread('female','left');
const rotation=new THREE.Quaternion().setFromEuler(new THREE.Euler(.37,.61,-.28));
checkThread('male','right',rotation);
const smooth=detectThreadCandidates(makeThreadedSurface({gender:'male',handedness:'right',threaded:false}));
assert.equal(smooth.length,0,'a smooth cylindrical shank must not be reported as threaded');
console.log('Thread recognition PASS · male, female, right/left hand, rotated-axis, and smooth-shank rejection · 4/4');
