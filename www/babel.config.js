module.exports = {
  presets: [
    '@vue/cli-plugin-babel/preset'
  ],
  plugins: [
    // Vue's preset always adds the class-properties plugin, which then refuses classes with
    // #private methods unless this one is enabled too. With transpileDependencies: true, Babel
    // also compiles node_modules, where JBrowse's dependencies use them (@jbrowse/quick-lru).
    '@babel/plugin-transform-private-methods'
  ]
}
