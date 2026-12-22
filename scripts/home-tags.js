'use strict';

/**
 * 首页自定义 Tag：把 source/index.md 里的长 HTML 收敛成「填表」式的 YAML 正文。
 *
 * 用法：
 *   {% home_hero %}
 *   no: "01"
 *   ...
 *   {% endhome_hero %}
 *
 * 约定（改内容前先看这里）：
 *   1. 模板放在 scripts/.home-tags/ 下。目录以点开头，Hexo 的脚本加载器会跳过它，
 *      否则 .njk 会被当成 JS 编译并报 "Script load failed"（下划线前缀不管用，
 *      加载器只忽略点开头的名字）。
 *   2. YAML 值里若含「冒号 + 空格」，必须加引号，例如 title: "A: B"。
 *   3. 形如 2026.12 / 2026.10 的值会被 YAML 当成数字（2026.10 → 2026.1），
 *      日期一律写成带引号的字符串：date: "2026.12.16"。
 *   4. YAML 正文不要以 --- 开头，Hexo 的 yaml 渲染器会把它当 front-matter 剥掉。
 */

const path = require('path');

const TPL_DIR = path.join(__dirname, '.home-tags');

const TAGS = {
  home_hero: { template: 'hero', required: ['no', 'hello', 'name', 'tagline', 'intro', 'profile'] },
  home_posts: { template: 'posts', required: ['no', 'items'] },
  home_pubs: { template: 'pubs', required: ['no', 'items'] },
  home_socials: { template: 'socials', required: [] }
};

/**
 * 渲染 .home-tags 下的模板。
 * 输出必须压掉空行：markdown-it 遇到空行就结束 HTML 块，片段会被包进 <p> 而破坏布局。
 */
function render(template, data) {
  const html = hexo.render.renderSync(
    { path: path.join(TPL_DIR, `${template}.njk`), engine: 'njk' },
    data
  );
  return html.replace(/\n[ \t]*\n+/g, '\n');
}

/** 把 tag 之间的 YAML 正文解析成对象或数组 */
function parseForm(tagName, content) {
  const text = (content || '').trim();
  if (!text) {
    hexo.log.warn(`[home] ${tagName} 的正文为空，已跳过`);
    return null;
  }
  try {
    return hexo.render.renderSync({ text, engine: 'yaml' });
  } catch (err) {
    hexo.log.error(`[home] ${tagName} 的 YAML 解析失败：${err.message}`);
    return null;
  }
}

/** 本人姓名支持写成字符串或数组，统一成数组供模板做 in 判断；没填时给空数组避免模板报错 */
function normalizeIdentity(data) {
  if (data && !Array.isArray(data)) {
    data.me = [].concat(data.me == null ? [] : data.me).map(name => String(name).trim());
  }
  return data;
}

Object.entries(TAGS).forEach(([tagName, { template, required }]) => {
  hexo.extend.tag.register(tagName, (args, content) => {
    const data = normalizeIdentity(parseForm(tagName, content));
    if (!data) return '';

    if (!Array.isArray(data)) {
      const missing = required.filter(key => {
        const value = data[key];
        return value == null || value === '' || (Array.isArray(value) && !value.length);
      });
      if (missing.length) hexo.log.warn(`[home] ${tagName} 缺少字段：${missing.join(', ')}`);
    }

    return render(template, data);
  }, { ends: true });
});
