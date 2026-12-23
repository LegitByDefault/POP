import ReactDOM from 'react-dom/client';
import App from './App';
import './style.css';

// The viewport owns an imperative WebGL renderer and animation loop. Avoid React's
// development-only StrictMode effect replay here: it tears down and recreates the
// renderer/canvas during startup, which can leave browser WebGL resources unstable.
ReactDOM.createRoot(document.getElementById('root')!).render(<App />);
