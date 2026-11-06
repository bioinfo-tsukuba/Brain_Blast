import { defineConfig } from 'vitest/config';
import react from '@vitejs/plugin-react';

// Project-scoped GitHub Pages needs base "/<repo>/": build with VITE_BASE=/<repo>/ npm run build
export default defineConfig({
  base: process.env.VITE_BASE ?? '/',
  plugins: [react()],
  test: { environment: 'node', include: ['src/tests/**/*.test.ts'] },
});
