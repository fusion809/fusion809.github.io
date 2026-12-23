function toggleTOC() {
    const toc = document.getElementById("toc-panel");
    if (!toc) {
        // Panel not yet loaded; retry shortly
        setTimeout(toggleTOC, 10);
        return;
    }
    toc.style.display = (toc.style.display === "none" || toc.style.display === "") ? "block" : "none";
}

function headingText(heading) {
    const clone = heading.cloneNode(true);
    // KaTeX includes both visible HTML and MathML in each formula. The
    // MathML duplicates the visible text when read with textContent.
    clone.querySelectorAll(".katex-mathml").forEach(mathml => mathml.remove());
    return clone.textContent.trim();
}

function addH1ToTOC(tocPanel, tocList, headers) {
    const allHeaders = headers || tocList;
    if (!allHeaders || !allHeaders.length) return;
    const titleH1 = allHeaders.find(h => h.tagName === "H1" || h.closest(".header"));
    if (!titleH1) return;
    if (!titleH1.id) titleH1.id = headingText(titleH1).replace(/\s+/g, "-").toLowerCase();
    let label = headingText(titleH1);
    if (!label) return;
    var text = '<span id="h1_toc">' + label + '</span>';
    tocPanel.insertAdjacentHTML("afterbegin", `<a href="#${titleH1.id}">${text}</a>`);
}

function addHeadersToTOC(tocList, headers) {
    let titleH1Skipped = false;
    headers.forEach(h => {
        if (!h.id) h.id = headingText(h).replace(/\s+/g, "-").toLowerCase();
        let label = headingText(h);
        if (!label) return;

        // Skip the very first H1 (the page title), as it is rendered at the top of the navigation panel
        if (!titleH1Skipped && (h.tagName === "H1" || h.closest(".header"))) {
            titleH1Skipped = true;
            return;
        }

        const match = h.tagName.match(/^H(\d)$/i);
        const level = match ? parseInt(match[1], 10) : 1;
        const prefix = level > 1 ? "-".repeat(level - 1) : "";

        const li = document.createElement("li");
        li.innerHTML = `<a href="#${h.id}">${prefix}${label}</a>`;
        tocList.appendChild(li);
    });
}

function addTablesToTOC(tocList, tables) {
    tables.forEach(table => {
        const id = table.id;
        if (!id || table.classList.contains("fndef") || id.startsWith("fndef") || id.startsWith("fn:")) return;
        const suffix = id;
        const infoEl = document.getElementById("info" + suffix);
        var label;
        if (id == "parameterForm") {
            label = "Simulation parameter form"
        } else if (id == "buttontable") {
            label = "Table of plot, tabulation and animation trigger buttons."
        } else if (infoEl) {
            label = infoEl.textContent.trim();
        } else {
            var suff = id.replace(/([A-Z])/g, (match) => ' ' + match.toLowerCase()).trim();
            suff = suff.replace(/ theta/g, ", θ");
            suff = suff.replace(/minimum and maximum/, "minimum and maximum, ");
            suff = suff + ".";
            label = suff.charAt(0).toUpperCase() + suff.slice(1)
        }
        const li = document.createElement("li");
        li.innerHTML = `<a href="#${id}">${label.replace(/container/gi, "animation").trim()}</a>`;

        tocList.appendChild(li);
    });
}

function generateContLabel(id, content) {
    // If infoEl is missing or empty, fallback to a cleaned-up version of the ID
    const rawSuffix = id.replace(/^container/, "");
    if (rawSuffix == "tableOutputs") {
        label = "Table of outputs"
    } else if (id == "container") {
        label = "System animation"
    } else if (/animationSIR/.test(content)) {
        label = "Animation of S, I and R phase plot."
    } else if (/animationSER/.test(content)) {
        label = "Animation of S, E and R phase plot."
    } else if (/animationEIR/.test(content)) {
        label = "Animation of E, I and R phase plot."
    } else if (/animationSEI/.test(content)) {
        label = "Animation of S, E and I phase plot."
    } else if (/animation/.test(content)) {
        let suff = rawSuffix.replace(/([A-Z])/g, (match) => ' ' + match.toLowerCase()).trim();
        suff = suff.replace(/([a-zA-Z])(\d)$/g, '$1<sub>$2</sub>');
        suff = suff.replace(/(\d)/, "<sub>$1</sub>");
        suff = suff.replace(/theta/g, "θ");
        label = `Animation of ${suff} plot`
    } else if (/errorPlot/.test(content)) {
        label = "Error plot"
    } else if (/phasePlotXYZ/.test(content)) {
        label = "3D phase plot of x, y and z."
    } else if (/phasePlotXY/.test(content)) {
        label = "Phase plot of y vs x."
    } else if (/phasePlotXZ/.test(content)) {
        label = "Phase plot of z vs x."
    } else if (/phasePlotYZ/.test(content)) {
        label = "Phase plot of z vs y."
    } else if (/phasePlotSIR/.test(content)) {
        label = "3D phase plot of S, I and R."
    } else if (/phasePlotEIR/.test(content)) {
        label = "3D phase plot of E, I and R."
    } else if (/phasePlotSER/.test(content)) {
        label = "3D phase plot of S, E and R."
    } else if (/phasePlotSEI/.test(content)) {
        label = "3D phase plot of S, E and I."
    } else if (/phasePlotSI/.test(content)) {
        label = "Phase plot of I vs S."
    } else if (/phasePlotSR/.test(content)) {
        label = "Phase plot of R vs S."
    } else if (/phasePlotIR/.test(content)) {
        label = "Phase plot of R vs I."
    } else if (/phasePlot/.test(content)) {
        let suff = rawSuffix.replace(/phasePlot/, "").replace(/([A-Z])/g, (match) => ' ' + match.toLowerCase()).trim();
        if (suff) {
            suff = suff.replace(/\s([a-zA-Z]*\d)$/, ' vs $1').replace(/\s([a-zA-Z]*)$/, ' vs $1');
            suff = suff.replace(/([a-zA-Z])(\d)$/g, '$1<sub>$2</sub>');
            suff = suff.replace(/d([a-zA-Z0-9]*)/, "d$1/dt")
            suff = suff.replace(/(\d)/, "<sub>$1</sub>");
            suff = suff.replace(/theta/g, "θ");
            label = `Phase plot of ${suff}`
        } else {
            label = "Phase plot"
        }
    } else if (/pendulum.*Plot/.test(content) || /timePlot/.test(content)) {
        suff = rawSuffix.replace(/([A-Z])/g, (match) => ' ' + match.toLowerCase()).trim();
        label = suff.charAt(0).toUpperCase() + suff.slice(1)
    } else if (/[pP]lot/.test(content)) {
        let suff = rawSuffix.replace(/([A-Z])/g, (match) => ' ' + match.toLowerCase()).trim();
        suff = suff.charAt(0).toUpperCase() + suff.slice(1)
        suff = suff.replace(/[pP]lot /, "Plot of ");
        // Replace digits after a letter with <sub>digit>
        suff = suff.replace(/\s([a-zA-Z]*\d)$/, ' vs $1').replace(/\s([a-zA-Z]*)$/, ' vs $1');
        suff = suff.replace(/d([a-zA-Z0-9]*)/, "d$1/dt")
        suff = suff.replace(/([a-zA-Z])(\d)$/g, '$1<sub>$2</sub>');
        suff = suff.replace(/theta/g, "θ");
        // Add "vs" before the last variable with subscript (or number)
        label = suff.replace(/(\d)/, "<sub>$1</sub>")
    } else if (rawSuffix) {
        label = `Figure ${rawSuffix}`
    } else {
        label = id;
    }
    return label;
}
function addContainersToTOC(tocList, containers) {
    containers.forEach(div => {
        const id = div.id;
        var suffix = id.replace(/^container/, "");
        const infoEl = document.getElementById("info" + suffix);
        let label = infoEl?.textContent.trim();
        const content = document.getElementById(id).innerHTML;
        if (!label) label = generateContLabel(id, content);
        if (!div.id) return;
        const li = document.createElement("li");
        li.innerHTML = `<a href="#${id}">${label.replace(/container/gi, "animation").trim()}</a>`;
        tocList.appendChild(li);
    });
}
function createTOC() {
    const tocPanel = document.getElementById("toc-panel");
    tocPanel.innerHTML = '<ul id="toc-list" style="list-style: none; padding-left: 0;"></ul>';
    const headers = [...document.querySelectorAll('h1, h2, h3:not(div.page-foot h3):not(div[id^="container"] h3), h4:not(div.page-foot h4), h5')];
    const containers = [...document.querySelectorAll("div[id^='container']")];
    const tables = [...document.querySelectorAll("table:not(.fndef):not([id^='fndef'])")];
    const tocList = document.getElementById("toc-list");
    addH1ToTOC(tocPanel, tocList, headers);
    addHeadersToTOC(tocList, headers);
    addTablesToTOC(tocList, tables);
    addContainersToTOC(tocList, containers);
}

async function numberFiguresAndReferences() {
    try {
        const response = await fetch("/libs/common/fidello-visual-numbers.json", { cache: "no-cache" });
        if (!response.ok) return;
        const numbers = await response.json();
        window.__fidelloVisualNumbers = numbers;
        const visualLabel = id => id.replace(/^fidello-single-section-\d+-/, "");
        updateFidelloChapterNavigation(numbers.chapters || []);
        document.querySelectorAll("figure[id]").forEach(fig => {
            const number = numbers.figures[visualLabel(fig.id)];
            if (number === undefined) return;
            fig.dataset.figureNumber = String(number);
            const caption = fig.querySelector("figcaption");
            if (caption) caption.dataset.figureNumber = String(number);
        });
        document.querySelectorAll(".code-listing-num[data-label]").forEach(span => {
            const number = numbers.listings[span.dataset.label];
            if (number !== undefined) span.textContent = String(number);
        });
        document.querySelectorAll("a.figref, a.figref-full").forEach(link => {
            const target = new URL(link.href, window.location.href);
            const id = visualLabel(decodeURIComponent(target.hash.slice(1)));
            const number = numbers.figures[id];
            if (!id || number === undefined) return;
            link.textContent = link.classList.contains("figref-full") ? `Figure ${number}` : String(number);
        });
        document.querySelectorAll(".code-listing-ref[data-label] .code-listing-number").forEach(link => {
            const label = link.closest(".code-listing-ref").dataset.label;
            const number = numbers.listings[label];
            if (number !== undefined) link.textContent = String(number);
        });
        document.querySelectorAll(".eqref[data-eqref]").forEach(span => {
            const label = span.dataset.eqref;
            const equation = numbers.equations[label];
            if (!equation) return;
            const link = document.createElement("a");
            link.href = equation.href + "#" + encodeURIComponent(label);
            link.textContent = String(equation.number);
            span.replaceChildren(document.createTextNode("("), link, document.createTextNode(")"));
        });
        setupEquationPreviews();
    } catch (error) {
        console.error("Could not load Fidello figure and code listing numbers.", error);
    }
}

function updateFidelloChapterNavigation(chapters) {
    const currentPath = window.location.pathname.replace(/index\.html$/, "").replace(/\/?$/, "/");
    const chapterIndex = chapters.findIndex(chapter =>
        new URL(chapter.href, window.location.href).pathname === currentPath
    );
    if (chapterIndex < 0) return;

    const navParagraph = [...document.querySelectorAll(".franklin-content p")].find(paragraph =>
        [...paragraph.querySelectorAll("a")].some(link => {
            const target = new URL(link.href, window.location.href);
            return target.pathname === "/fidello/" && link.textContent.trim() === "Table of contents";
        })
    );
    if (!navParagraph) return;

    function makeLink(text, href) {
        const link = document.createElement("a");
        link.href = href;
        link.textContent = text;
        return link;
    }

    const previous = chapterIndex === 0
        ? makeLink("← Introduction", "/fidello/")
        : makeLink("← " + chapters[chapterIndex - 1].title, chapters[chapterIndex - 1].href);
    const contents = makeLink("Table of contents", "/fidello/");
    navParagraph.replaceChildren(previous, document.createTextNode(" | "), contents);
    if (chapterIndex + 1 < chapters.length) {
        navParagraph.append(document.createTextNode(" | "));
        navParagraph.append(makeLink(chapters[chapterIndex + 1].title + " →", chapters[chapterIndex + 1].href));
    }
    (navParagraph.closest(".fidello-nav") || navParagraph).classList.add("fidello-nav");
}

function setupEquationPreviews() {
    const links = document.querySelectorAll(
        '.eqref a[href*="#"], a.eqref[href*="#"], ' +
        'h1 a[href*="#"]:not(.header-anchor), h2 a[href*="#"]:not(.header-anchor), ' +
        'h3 a[href*="#"]:not(.header-anchor), h4 a[href*="#"]:not(.header-anchor), ' +
        'h5 a[href*="#"]:not(.header-anchor)'
    );
    if (!links.length) return;

    const tooltip = document.createElement("div");
    tooltip.className = "equation-preview nonumber";
    tooltip.setAttribute("role", "tooltip");
    tooltip.hidden = true;
    document.body.appendChild(tooltip);

    const texCache = new Map();
    let hideTimer;
    let requestId = 0;

    function loadKatex() {
        if (window.katex) return Promise.resolve();
        if (window._equationKatexPromise) return window._equationKatexPromise;
        const style = document.createElement("link");
        style.rel = "stylesheet";
        style.href = "/libs/katex/katex.min.css";
        document.head.appendChild(style);
        window._equationKatexPromise = new Promise((resolve, reject) => {
            const script = document.createElement("script");
            script.src = "/libs/katex/katex.min.js";
            script.onload = resolve;
            script.onerror = reject;
            document.head.appendChild(script);
        });
        return window._equationKatexPromise;
    }

    function findEquationTex(doc, id) {
        const anchor = doc.getElementById(id);
        if (!anchor) return null;
        const number = anchor.dataset.eqnum || null;

        // Numbered align blocks can have several equation anchors immediately
        // before a single rendered KaTeX block. Resolve from that block first:
        // the document-wide walker below can otherwise encounter unrelated
        // rendered math between the anchor and its display equation.
        let sibling = anchor.nextElementSibling;
        while (sibling?.matches("a.anchor[data-eqnum]")) sibling = sibling.nextElementSibling;
        if (sibling) {
            const annotation = sibling.matches('annotation[encoding="application/x-tex"]')
                ? sibling
                : sibling.querySelector('annotation[encoding="application/x-tex"]');
            if (annotation?.textContent.trim()) {
                return { tex: annotation.textContent.trim(), number };
            }
            const display = sibling.matches(".numbered-align, .katex-display")
                ? sibling
                : sibling.querySelector(".katex-display");
            const source = display?.textContent || sibling.textContent || "";
            const match = source.match(/\\\[([\s\S]*?)\\\]/);
            if (match) return { tex: match[1].trim(), number };
        }

        const root = doc.body || doc.documentElement;
        const walker = doc.createTreeWalker(
            root,
            NodeFilter.SHOW_ELEMENT | NodeFilter.SHOW_TEXT
        );
        walker.currentNode = anchor;
        let sawContent = false;
        let node;
        for (let i = 0; i < 1000 && (node = walker.nextNode()); i++) {
            if (node.nodeType === Node.ELEMENT_NODE) {
                if (node.matches("a.anchor[data-eqnum]")) {
                    if (sawContent) break;
                    continue;
                }
                const annotation = node.querySelector('annotation[encoding="application/x-tex"]');
                if (annotation && annotation.textContent.trim()) {
                    return { tex: annotation.textContent.trim(), number };
                }
            }
            const text = node.textContent || "";
            const match = text.match(/\\\[([\s\S]*?)\\\]/);
            if (match) return { tex: match[1].trim(), number };
            if (text.trim()) sawContent = true;
        }
        return null;
    }

    function selectEquationRow(tex, number) {
        if (!number) return tex;
        const begin = tex.match(/\\begin\{(align\*?|alignat\*?|aligned|alignedat)\}(?:\{(\d+)\})?/);
        if (!begin) return tex;
        const end = `\\end{${begin[1]}}`;
        const bodyStart = begin.index + begin[0].length;
        const bodyEnd = tex.lastIndexOf(end);
        if (bodyEnd < bodyStart) return tex;
        const body = tex.slice(bodyStart, bodyEnd);
        const rows = [];
        const tokenPattern = /\\begin\{[^}]+\}|\\end\{[^}]+\}|\\\\|[{}]/g;
        let start = 0;
        let depth = 0;
        let braceDepth = 0;
        let token;
        while ((token = tokenPattern.exec(body))) {
            const value = token[0];
            if (value.startsWith("\\begin{")) depth++;
            else if (value.startsWith("\\end{")) depth = Math.max(0, depth - 1);
            else if (value === "{") braceDepth++;
            else if (value === "}") braceDepth = Math.max(0, braceDepth - 1);
            else if (value === "\\\\" && depth === 0 && braceDepth === 0) {
                rows.push(body.slice(start, token.index).trim());
                start = tokenPattern.lastIndex;
            }
        }
        rows.push(body.slice(start).trim());
        const tag = new RegExp(`\\\\tag\\s*\\{\\s*${number}\\s*\\}`);
        const rowIndex = rows.findIndex(candidate => tag.test(candidate));
        if (rowIndex < 0) return tex;
        let firstRow = rowIndex;
        const hasLeftHandSide = row => row.split("&", 1)[0].trim() !== "";
        if (!hasLeftHandSide(rows[rowIndex])) {
            while (firstRow > 0 && !hasLeftHandSide(rows[firstRow])) firstRow--;
        }
        const previewRows = rows.slice(firstRow, rowIndex + 1).map(row =>
            row.replace(/\\tag\s*\{\s*\d+\s*\}/g, "")
                .replace(/\\(?:notag|nonumber)(?:\{\})?/g, "")
                .trim()
        );
        const previewBegin = begin[1].startsWith("alignat")
            ? `\\begin{alignedat}{${begin[2] || 1}}`
            : "\\begin{aligned}";
        const previewEnd = begin[1].startsWith("alignat") ? "\\end{alignedat}" : "\\end{aligned}";
        return previewBegin + "\n" + previewRows.join(" " + "\\\\" + "\n") + "\n" + previewEnd;
    }

    async function getEquationTex(link) {
        const target = new URL(link.href, window.location.href);
        const id = decodeURIComponent(target.hash.slice(1));
        if (target.origin !== window.location.origin || !id) return null;
        const key = target.pathname + "#" + id;
        if (texCache.has(key)) return texCache.get(key);
        const promise = (async () => {
            if (target.pathname === window.location.pathname) {
                const localEquation = findEquationTex(document, id);
                if (localEquation) return localEquation;
                const source = window.__fidelloSinglePageAnchorSources?.get(id);
                if (!source) return null;
                const sourceUrl = new URL(source.url, window.location.href);
                sourceUrl.hash = source.id;
                const response = await fetch(sourceUrl.href, { credentials: "same-origin" });
                if (!response.ok) return null;
                const html = await response.text();
                const parsed = new DOMParser().parseFromString(html, "text/html");
                return findEquationTex(parsed, source.id);
            }
            const response = await fetch(target.href, { credentials: "same-origin" });
            if (!response.ok) return null;
            const html = await response.text();
            const parsed = new DOMParser().parseFromString(html, "text/html");
            return findEquationTex(parsed, id);
        })();
        texCache.set(key, promise);
        return promise;
    }

    function position(link) {
        const rect = link.getBoundingClientRect();
        const width = tooltip.offsetWidth;
        const left = Math.max(8, Math.min(rect.left, window.innerWidth - width - 8));
        const top = rect.bottom + tooltip.offsetHeight + 12 < window.innerHeight
            ? rect.bottom + 8
            : Math.max(8, rect.top - tooltip.offsetHeight - 8);
        tooltip.style.left = `${left}px`;
        tooltip.style.top = `${top}px`;
    }

    async function show(link) {
        clearTimeout(hideTimer);
        const currentRequest = ++requestId;
        tooltip.textContent = "Loading equation…";
        tooltip.hidden = false;
        position(link);
        try {
            const equation = await getEquationTex(link);
            if (currentRequest !== requestId) return;
            if (!equation) {
                tooltip.textContent = "Equation preview unavailable.";
                return;
            }
            await loadKatex();
            if (currentRequest !== requestId) return;
            const tex = selectEquationRow(equation.tex, equation.number);
            window.katex.render(tex, tooltip, { displayMode: true, throwOnError: false });
            position(link);
        } catch (error) {
            if (currentRequest === requestId) tooltip.textContent = "Equation preview unavailable.";
        }
    }

    function hideSoon() {
        clearTimeout(hideTimer);
        hideTimer = setTimeout(() => {
            requestId++;
            tooltip.hidden = true;
        }, 120);
    }

    links.forEach(link => {
        if (link.dataset.equationPreviewBound) return;
        link.dataset.equationPreviewBound = "true";
        link.addEventListener("mouseenter", () => show(link));
        link.addEventListener("mouseleave", hideSoon);
        link.addEventListener("focus", () => show(link));
        link.addEventListener("blur", hideSoon);
    });

    // In prose such as "Equation (35)", only the number is an anchor. Bind
    // the containing heading too so hovering the full reference in a heading
    // opens the same preview.
    document.querySelectorAll("h1 .eqref, h2 .eqref, h3 .eqref, h4 .eqref, h5 .eqref")
        .forEach(reference => {
            const link = reference.matches("a[href*='#']")
                ? reference
                : reference.querySelector("a[href*='#']") ||
                    reference.closest("h1, h2, h3, h4, h5")
                        ?.querySelector("a[href*='#']:not(.header-anchor)");
            const heading = reference.closest("h1, h2, h3, h4, h5");
            if (!link || !heading || heading.dataset.equationPreviewBound) return;
            heading.dataset.equationPreviewBound = "true";
            heading.addEventListener("mouseenter", () => show(link));
            heading.addEventListener("mouseleave", hideSoon);
            heading.addEventListener("focusin", () => show(link));
            heading.addEventListener("focusout", hideSoon);
        });
}

function setupFigurePreviews() {
    const links = [...document.querySelectorAll("a.figref, a.figref-full")]
        .filter(link => !link.dataset.figurePreviewBound);
    if (!links.length) return;

    const tooltip = document.createElement("div");
    tooltip.className = "figure-preview";
    tooltip.setAttribute("role", "tooltip");
    tooltip.hidden = true;
    document.body.appendChild(tooltip);

    const figureCache = new Map();
    let hideTimer;
    let requestId = 0;

    function findFigure(doc, id) {
        return [...doc.querySelectorAll("figure[id]")].find(figure => figure.id === id) || null;
    }

    async function getFigure(link) {
        const linkedTarget = new URL(link.href, window.location.href);
        const id = decodeURIComponent(linkedTarget.hash.slice(1));
        if (linkedTarget.origin !== window.location.origin || !id) return null;
        const localFigure = findFigure(document, id);
        const route = window.__fidelloVisualNumbers?.figureRoutes[id];
        const target = route
            ? new URL(route + "#" + encodeURIComponent(id), window.location.href)
            : linkedTarget;
        const key = target.pathname + "#" + id;
        if (figureCache.has(key)) return figureCache.get(key);
        const promise = (async () => {
            let source;
            if (localFigure && localFigure.tagName.toLowerCase() === "figure") {
                source = localFigure;
            } else {
                const response = await fetch(target.href, { credentials: "same-origin" });
                if (!response.ok) return null;
                const html = await response.text();
                source = findFigure(new DOMParser().parseFromString(html, "text/html"), id);
            }
            if (!source || source.tagName.toLowerCase() !== "figure") return null;
            const figure = source.cloneNode(true);
            figure.removeAttribute("id");
            figure.removeAttribute("style");
            figure.querySelectorAll("[id]").forEach(node => node.removeAttribute("id"));
            figure.style.float = "none";
            figure.querySelectorAll("img").forEach(image => {
                image.src = new URL(image.getAttribute("src"), target.href).href;
            });
            const number = window.__fidelloVisualNumbers?.figures[id];
            const caption = figure.querySelector("figcaption");
            if (caption && number !== undefined) caption.dataset.figureNumber = String(number);
            return figure;
        })();
        figureCache.set(key, promise);
        return promise;
    }

    function position(link) {
        const rect = link.getBoundingClientRect();
        const width = tooltip.offsetWidth;
        const left = Math.max(8, Math.min(rect.left, window.innerWidth - width - 8));
        const top = rect.bottom + tooltip.offsetHeight + 12 < window.innerHeight
            ? rect.bottom + 8
            : Math.max(8, rect.top - tooltip.offsetHeight - 8);
        tooltip.style.left = `${left}px`;
        tooltip.style.top = `${top}px`;
    }

    async function show(link) {
        clearTimeout(hideTimer);
        const currentRequest = ++requestId;
        tooltip.textContent = "Loading figure…";
        tooltip.hidden = false;
        position(link);
        try {
            await window.__fidelloVisualNumbersReady;
            const figure = await getFigure(link);
            if (currentRequest !== requestId) return;
            if (!figure) {
                tooltip.textContent = "Figure preview unavailable.";
                return;
            }
            tooltip.replaceChildren(figure);
            position(link);
            tooltip.querySelectorAll("img").forEach(image => {
                if (!image.complete) image.addEventListener("load", () => position(link), { once: true });
            });
        } catch (error) {
            if (currentRequest === requestId) tooltip.textContent = "Figure preview unavailable.";
        }
    }

    function hideSoon() {
        clearTimeout(hideTimer);
        hideTimer = setTimeout(() => {
            requestId++;
            tooltip.hidden = true;
        }, 120);
    }

    links.forEach(link => {
        link.dataset.figurePreviewBound = "true";
        link.addEventListener("mouseenter", () => show(link));
        link.addEventListener("mouseleave", hideSoon);
        link.addEventListener("focus", () => show(link));
        link.addEventListener("blur", hideSoon);
    });
    tooltip.addEventListener("mouseenter", () => clearTimeout(hideTimer));
    tooltip.addEventListener("mouseleave", hideSoon);
}

function setupCitationPreviews() {
    const links = [...document.querySelectorAll("a.citation[href*='#']")]
        .filter(link => !link.dataset.citationPreviewBound);
    if (!links.length) return;

    const tooltip = document.createElement("div");
    tooltip.className = "citation-preview";
    tooltip.setAttribute("role", "tooltip");
    tooltip.hidden = true;
    document.body.appendChild(tooltip);

    const entryCache = new Map();
    let hideTimer;
    let requestId = 0;

    function decodeEntry(encoded) {
        const bytes = Uint8Array.from(atob(encoded), character => character.charCodeAt(0));
        return new TextDecoder().decode(bytes);
    }

    async function getEntry(link) {
        const target = new URL(link.href, window.location.href);
        const id = decodeURIComponent(target.hash.slice(1));
        if (target.origin !== window.location.origin || !id) return null;
        const key = target.pathname + "#" + id;
        if (entryCache.has(key)) return entryCache.get(key);

        const promise = (async () => {
            let source = target.pathname === window.location.pathname
                ? document.getElementById(id)
                : null;
            if (!source) {
                const encoded = link.dataset.bibEntry;
                if (encoded) {
                    const item = document.createElement("li");
                    item.innerHTML = decodeEntry(encoded);
                    return item;
                }
                const response = await fetch(target.href, { credentials: "same-origin" });
                if (!response.ok) return null;
                const parsed = new DOMParser().parseFromString(await response.text(), "text/html");
                source = parsed.getElementById(id);
            }
            if (!source || source.tagName.toLowerCase() !== "li") return null;
            const item = source.cloneNode(true);
            item.removeAttribute("id");
            return item;
        })();
        entryCache.set(key, promise);
        return promise;
    }

    function position(link) {
        const rect = link.getBoundingClientRect();
        const width = tooltip.offsetWidth;
        const left = Math.max(8, Math.min(rect.left, window.innerWidth - width - 8));
        const top = rect.bottom + tooltip.offsetHeight + 12 < window.innerHeight
            ? rect.bottom + 8
            : Math.max(8, rect.top - tooltip.offsetHeight - 8);
        tooltip.style.left = `${left}px`;
        tooltip.style.top = `${top}px`;
    }

    async function show(link) {
        clearTimeout(hideTimer);
        const currentRequest = ++requestId;
        tooltip.textContent = "Loading reference…";
        tooltip.hidden = false;
        position(link);
        try {
            const entry = await getEntry(link);
            if (currentRequest !== requestId) return;
            if (!entry) {
                tooltip.textContent = "Reference preview unavailable.";
                return;
            }
            tooltip.replaceChildren(entry);
            position(link);
        } catch (error) {
            if (currentRequest === requestId) tooltip.textContent = "Reference preview unavailable.";
        }
    }

    function hideSoon() {
        clearTimeout(hideTimer);
        hideTimer = setTimeout(() => {
            requestId++;
            tooltip.hidden = true;
        }, 120);
    }

    links.forEach(link => {
        link.dataset.citationPreviewBound = "true";
        link.addEventListener("mouseenter", () => show(link));
        link.addEventListener("mouseleave", hideSoon);
        link.addEventListener("focus", () => show(link));
        link.addEventListener("blur", hideSoon);
    });
    tooltip.addEventListener("mouseenter", () => clearTimeout(hideTimer));
    tooltip.addEventListener("mouseleave", hideSoon);
}

function setupCodeListingPreviews() {
    const links = [...document.querySelectorAll(".code-listing-ref .code-listing-number[href]")]
        .filter(link => !link.dataset.codeListingPreviewBound);
    if (!links.length) return;

    const tooltip = document.createElement("div");
    tooltip.className = "code-listing-preview";
    tooltip.setAttribute("role", "tooltip");
    tooltip.hidden = true;
    document.body.appendChild(tooltip);

    const listingCache = new Map();
    let hideTimer;
    let requestId = 0;

    async function getListing(link) {
        const label = link.closest(".code-listing-ref").dataset.label;
        await window.__fidelloVisualNumbersReady;
        const route = window.__fidelloVisualNumbers?.listingRoutes?.[label];
        const target = route
            ? new URL(route + "#" + encodeURIComponent(label), window.location.href)
            : new URL(link.href, window.location.href);
        if (target.origin !== window.location.origin || !label) return null;
        const key = target.pathname + "#" + label;
        if (listingCache.has(key)) return listingCache.get(key);

        const promise = (async () => {
            let source = target.pathname === window.location.pathname
                ? document.getElementById(label)
                : null;
            if (!source) {
                const response = await fetch(target.href, { credentials: "same-origin" });
                if (!response.ok) return null;
                const parsed = new DOMParser().parseFromString(await response.text(), "text/html");
                source = parsed.getElementById(label);
            }
            if (!source || !source.classList.contains("code-listing")) return null;
            const listing = document.createElement("div");
            const caption = source.querySelector(".code-listing-caption");
            const pre = source.querySelector("pre");
            if (caption) listing.appendChild(caption.cloneNode(true));
            if (pre) {
                const code = pre.cloneNode(true);
                code.hidden = false;
                listing.appendChild(code);
            }
            return listing;
        })();
        listingCache.set(key, promise);
        return promise;
    }

    function position(link) {
        const rect = link.getBoundingClientRect();
        const width = tooltip.offsetWidth;
        const left = Math.max(8, Math.min(rect.left, window.innerWidth - width - 8));
        const top = rect.bottom + tooltip.offsetHeight + 12 < window.innerHeight
            ? rect.bottom + 8
            : Math.max(8, rect.top - tooltip.offsetHeight - 8);
        tooltip.style.left = `${left}px`;
        tooltip.style.top = `${top}px`;
    }

    async function show(link) {
        clearTimeout(hideTimer);
        const currentRequest = ++requestId;
        tooltip.textContent = "Loading code listing…";
        tooltip.hidden = false;
        position(link);
        try {
            const listing = await getListing(link);
            if (currentRequest !== requestId) return;
            if (!listing) {
                tooltip.textContent = "Code listing preview unavailable.";
                return;
            }
            tooltip.replaceChildren(listing);
            position(link);
        } catch (error) {
            if (currentRequest === requestId) tooltip.textContent = "Code listing preview unavailable.";
        }
    }

    function hideSoon() {
        clearTimeout(hideTimer);
        hideTimer = setTimeout(() => {
            requestId++;
            tooltip.hidden = true;
        }, 120);
    }

    links.forEach(link => {
        link.dataset.codeListingPreviewBound = "true";
        link.addEventListener("mouseenter", () => show(link));
        link.addEventListener("mouseleave", hideSoon);
        link.addEventListener("focus", () => show(link));
        link.addEventListener("blur", hideSoon);
    });
    tooltip.addEventListener("mouseenter", () => clearTimeout(hideTimer));
    tooltip.addEventListener("mouseleave", hideSoon);
}

function renderFidelloSinglePageReferences(root) {
    const decode = value => new TextDecoder().decode(
        Uint8Array.from(atob(value), character => character.charCodeAt(0))
    );
    const referenceId = key => "reference-" + Array.from(
        new TextEncoder().encode(key), byte => byte.toString(16).padStart(2, "0")
    ).join("");
    const entries = new Map();
    root.querySelectorAll("span[data-bib-key][data-bib-entry]").forEach(marker => {
        const key = decode(marker.dataset.bibKey);
        const entry = decode(marker.dataset.bibEntry);
        const id = referenceId(key);
        entries.set(id, entry);
        const link = document.createElement("a");
        link.className = "citation";
        link.href = "#" + id;
        link.dataset.bibEntry = marker.dataset.bibEntry;
        link.innerHTML = marker.innerHTML;
        marker.replaceWith(link);
    });
    root.querySelectorAll("span[data-bib-consume]").forEach(marker => {
        let remaining = Number.parseInt(marker.dataset.bibConsume || "0", 10);
        let node = marker.nextSibling;
        marker.remove();
        while (node && node.nodeType === Node.ELEMENT_NODE && node.tagName === "SCRIPT" &&
               node.textContent.includes("__bibReferenceListInstalled")) {
            node = node.nextSibling;
        }
        let inGroup = false;
        while (node && remaining > 0) {
            const next = node.nextSibling;
            if (node.nodeType === Node.TEXT_NODE) {
                const text = node.textContent;
                let index = 0;
                let output = "";
                while (index < text.length && remaining > 0) {
                    const character = text[index];
                    if (!inGroup) {
                        if (character === "{") inGroup = true;
                        else if (!/\s/.test(character)) {
                            output += text.slice(index);
                            break;
                        }
                    } else if (character === "}") {
                        inGroup = false;
                        remaining--;
                    }
                    index++;
                }
                if (remaining === 0 && index < text.length) output += text.slice(index);
                node.textContent = output;
            } else if (inGroup) {
                node.remove();
            } else {
                break;
            }
            node = next;
        }
    });
    root.querySelectorAll(".reference-list li[id]").forEach(item => {
        entries.set(item.id, item.innerHTML);
    });
    root.querySelectorAll(".reference-list").forEach(list => list.remove());
    if (!entries.size) return;

    // Different BibTeX keys can describe the same publication. Keep one row
    // for identical rendered references and redirect every citation to it.
    const uniqueEntries = new Map();
    const entryIdsByText = new Map();
    const duplicateIds = new Map();
    entries.forEach((entry, id) => {
        const content = document.createElement("template");
        content.innerHTML = entry;
        const text = content.content.textContent.replace(/\s+/g, " ").trim().toLocaleLowerCase();
        const canonicalId = entryIdsByText.get(text);
        if (canonicalId) duplicateIds.set(id, canonicalId);
        else {
            entryIdsByText.set(text, id);
            uniqueEntries.set(id, entry);
        }
    });
    if (duplicateIds.size) {
        root.querySelectorAll('a[href^="#"]').forEach(link => {
            const targetId = decodeURIComponent(link.getAttribute("href").slice(1));
            const canonicalId = duplicateIds.get(targetId);
            if (canonicalId) link.href = "#" + encodeURIComponent(canonicalId);
        });
    }

    const section = document.createElement("section");
    section.className = "reference-list";
    section.setAttribute("aria-labelledby", "reference-list-title");
    section.innerHTML = '<h1 id="reference-list-title">Reference list</h1><ul style="list-style:none;margin:0;padding-left:0;"></ul>';
    [...uniqueEntries.entries()]
        .sort((a, b) => a[1].replace(/<[^>]+>/g, "").localeCompare(b[1].replace(/<[^>]+>/g, "")))
        .forEach(([id, entry]) => {
            const item = document.createElement("li");
            item.id = id;
            item.style.paddingLeft = "2em";
            item.style.textIndent = "-2em";
            item.innerHTML = entry;
            section.querySelector("ul").appendChild(item);
        });
    const footer = root.querySelector('.page-foot');
    if (footer) root.insertBefore(section, footer);
    else root.appendChild(section);
}

document.addEventListener("DOMContentLoaded", function () {
    createTOC();
    window.__fidelloVisualNumbersReady = numberFiguresAndReferences();
    setupFigurePreviews();
    setupCitationPreviews();
    setupCodeListingPreviews();
    setupEquationPreviews();
    const sectionMap = new Map(); // ID → entry
    const tocLinks = document.querySelectorAll("#toc-list a");

    const observer = new IntersectionObserver((entries) => {
        entries.forEach(entry => {
            const id = entry.target.getAttribute("id");
            if (!id) return;

            if (entry.isIntersecting) {
                sectionMap.set(id, entry);
            } else {
                sectionMap.delete(id);
            }
        });

        let bestId = null;
        let bestRatio = 0;
        let bestTop = Infinity;

        sectionMap.forEach((entry, id) => {
            const ratio = entry.intersectionRatio;
            const top = entry.boundingClientRect.top;

            // Prefer highest visible ratio, break ties with top position
            if (ratio > bestRatio || (ratio === bestRatio && top < bestTop)) {
                bestRatio = ratio;
                bestTop = top;
                bestId = id;
            }
        });

        tocLinks.forEach(link => link.classList.remove("active"));
        if (bestId) {
            const activeLink = document.querySelector(`#toc-list a[href="#${bestId}"]`);
            if (activeLink) activeLink.classList.add("active");
        }
    }, {
        threshold: [0.1, 0.25, 0.5, 0.75], // tracks how much is visible
        rootMargin: "0px 0px -30% 0px" // helps delay early triggering
    });

    document.querySelectorAll("div[id^='container'], a[id^='anchor-'], h1, h2, h3, h4, h5, table:not(.fndef):not([id^='fndef'])").forEach(container => {
        observer.observe(container);
    });
});
