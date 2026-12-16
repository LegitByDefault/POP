import { useState } from 'react';
import Viewport from './Viewport';

export default function App() {
  const [running, setRunning] = useState(true);
  const [cutaway, setCutaway] = useState(true);
  const [view, setView] = useState('Perspective');
  const [showTracers, setShowTracers] = useState(true);
  return <main className="app-shell">
    <header className="topbar"><div className="brand"><span className="brand-mark">P</span><div><strong>POP</strong><small>PARTICLE / AIRFLOW VISUALIZATION</small></div></div><div className="top-status"><span className="dot"/> VISUAL DEMO <span className="divider"/> NOT A SOLVER RESULT</div></header>
    <section className="workspace">
      <aside className="sidebar">
        <div className="panel-heading">WORKSPACE</div>
        <button className="nav-item active">◈ <span>3D Viewport</span></button>
        <button className="nav-item" disabled>▧ <span>Geometry Import</span><em>Next</em></button>
        <button className="nav-item" disabled>⌁ <span>Simulation Setup</span><em>Next</em></button>
        <div className="side-section"><div className="panel-heading">VIEW CONTROLS</div>
          <label className="control-label">CAMERA PRESET</label>
          <select value={view} onChange={e=>setView(e.target.value)}>{['Perspective','Inlet / Side','Outlet','Top','Bottom','Front','Rear'].map(v=><option key={v}>{v}</option>)}</select>
          <label className="toggle"><input type="checkbox" checked={cutaway} onChange={e=>setCutaway(e.target.checked)}/> <span>Adaptive cutaway</span></label>
          <label className="toggle"><input type="checkbox" checked={showTracers} onChange={e=>setShowTracers(e.target.checked)}/> <span>Show flow tracers</span></label>
        </div>
        <div className="side-section"><div className="panel-heading">DEMO DOMAIN</div><div className="metric"><span>Geometry</span><b>Sample duct</b></div><div className="metric"><span>Flow field</span><b className="muted">Illustrative only</b></div><div className="metric"><span>Boundary data</span><b className="muted">Not configured</b></div></div>
        <div className="sidebar-foot">POP · EARLY WORKSPACE<br/>Geometry and rendering prototype</div>
      </aside>
      <section className="viewport-column"><div className="viewport-toolbar"><div><strong>3D WORKSPACE</strong><span className="crumb"> / Sample geometry</span></div><div className="toolbar-actions"><button onClick={()=>setRunning(!running)}>{running?'Ⅱ Pause':'▶ Resume'}</button><button onClick={()=>setView('Perspective')}>Reset view</button></div></div>
        <Viewport running={running} cutaway={cutaway} showTracers={showTracers} view={view}/>
        <div className="viewport-footer"><span><i className="legend wall"/> Solid geometry</span><span><i className="legend flow"/> Flow visualization</span><span>Drag: orbit · Wheel: zoom · Right-drag: pan</span></div>
      </section>
      <aside className="inspector"><div className="panel-heading">INSPECTOR</div><h3>Sample duct</h3><p className="subtle">Procedural demonstration geometry</p><div className="inspector-block"><h4>DISPLAY</h4><div className="metric"><span>Cutaway</span><b>{cutaway?'Enabled':'Disabled'}</b></div><div className="metric"><span>Tracers</span><b>{showTracers?'Visible':'Hidden'}</b></div><div className="metric"><span>Playback</span><b>{running?'Running':'Paused'}</b></div></div><div className="notice"><strong>Prototype boundary</strong><p>This first viewport demonstrates scene rendering, camera interaction, cutaway clipping, and illustrative tracer animation. It does not calculate fluid dynamics.</p></div><div className="inspector-block"><h4>COMING NEXT</h4><p className="subtle">Model import, unit normalization, attachment inspection, and solver interfaces.</p></div></aside>
    </section>
  </main>;
}