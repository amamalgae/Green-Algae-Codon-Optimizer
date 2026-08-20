import { defineConfig } from 'vitest/config';

// Kept separate from vite.config.ts: that one sets root to web/ for the app build, which
// would otherwise hide every test file from vitest.
export default defineConfig({
  test: {
    include: ['test/**/*.test.ts'],
    environment: 'node',
  },
});
