import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import { viteSingleFile } from 'vite-plugin-singlefile';

/**
 * The build produces one self-contained HTML file. Nothing is fetched at runtime, so the
 * page works from file:// and no sequence can leave the machine.
 */
export default defineConfig({
  root: 'web',
  // Relative, so the page works from file://, from a project subpath on GitHub Pages,
  // and from anywhere else it is copied to.
  base: './',
  plugins: [react(), viteSingleFile()],
  build: {
    outDir: '../dist',
    emptyOutDir: true,
    assetsInlineLimit: 100_000_000,
    chunkSizeWarningLimit: 10_000,
  },
});
