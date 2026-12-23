import { themes as prismThemes } from 'prism-react-renderer';
import type { Config } from '@docusaurus/types';
import type * as Preset from '@docusaurus/preset-classic';
import type { PluginOptions as DslPluginOptions } from '@easyops-cn/docusaurus-search-local';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

const config: Config = {
  title: 'Pangraph docs',
  tagline: 'Bioinformatic toolkit to align genome assemblies into pangenome graphs',
  favicon: 'img/favicon.ico',

  url: 'https://docs.pangraph.org', // FIXME
  baseUrl: '/',

  organizationName: 'neherlab',
  projectName: 'pangraph',

  onBrokenLinks: 'throw',
  onBrokenMarkdownLinks: 'warn',

  i18n: {
    defaultLocale: 'en',
    locales: ['en'],
  },

  presets: [
    [
      'classic',
      {
        docs: {
          routeBasePath: '/',
          sidebarPath: './sidebars.ts',
          editUrl: 'https://github.com/neherlab/pangraph/tree/master/docs',
          remarkPlugins: [remarkMath],
          rehypePlugins: [rehypeKatex],
        },
        blog: false,
        theme: {
          customCss: './src/custom.css',
        },
      } satisfies Preset.Options,
    ],
  ],

  themeConfig: {
    image: 'img/social.png',
    navbar: {
      title: 'Pangraph',
      logo: {
        alt: 'Pangraph logo',
        src: 'img/logo.svg',
      },
      items: [
        {
          href: 'https://github.com/neherlab/pangraph',
          label: 'GitHub',
          position: 'right',
        },
      ],
    },
    prism: {
      theme: prismThemes.vsLight,
      darkTheme: prismThemes.vsDark,
      additionalLanguages: ['bash', 'powershell', 'docker'],
    },
  } satisfies Preset.ThemeConfig,

  markdown: {
    mermaid: true,
  },

  plugins: [
    [
      '@docusaurus/plugin-client-redirects',
      {
        // Tutorial pages renamed in 2025 keep their old URLs.
        redirects: [
          { from: '/pypangraph/tutorial1', to: '/pypangraph/t01-load-graph/' },
          { from: '/pypangraph/tutorial2', to: '/pypangraph/t02-pangenome/' },
          { from: '/pypangraph/tutorial3', to: '/pypangraph/t03-block-alignments/' },
          { from: '/pypangraph/tutorial4', to: '/pypangraph/t04-core-synteny/' },
          { from: '/pypangraph/tutorial5', to: '/pypangraph/t05-dotplot/' },
          { from: '/tutorial/tutorial_1', to: '/tutorial/t01-building-pangraph/' },
          { from: '/tutorial/tutorial_2', to: '/tutorial/t02-pangraph-output-file/' },
          { from: '/tutorial/tutorial_3', to: '/tutorial/t03-exporting-sequences/' },
          { from: '/tutorial/tutorial_4', to: '/tutorial/t04-graph-projection/' },
          { from: '/tutorial/tutorial_5', to: '/tutorial/t05-example-plasmid-rearrangements/' },
          { from: '/tutorial/tutorial_6', to: '/tutorial/t06-example-resistance-gene-neighbourhood/' },
        ],
      },
    ],
  ],

  themes: [
    '@docusaurus/theme-mermaid',
    [
      '@easyops-cn/docusaurus-search-local',
      {
        docsRouteBasePath: '/',
        forceIgnoreNoIndex: true,
        hashed: true,
      } satisfies DslPluginOptions,
    ],
  ],

  scripts: [
    {
      'src': 'https://plausible.io/js/script.js',
      'defer': true,
      'data-domain': 'docs.pangraph.org',
    },
  ],
} satisfies Config;

export default config;
