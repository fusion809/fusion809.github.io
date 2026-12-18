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

function numberFiguresAndReferences() {
    const figures = document.querySelectorAll("figure[id]");
    const figMap = {};

    figures.forEach((fig, index) => {
        figMap[fig.id] = fig.dataset.figureNumber || index + 1;
        const caption = fig.querySelector("figcaption");
        if (caption && !caption.dataset.figureNumber) {
            caption.dataset.figureNumber = figMap[fig.id];
        }
    });

    document.querySelectorAll("a.figref").forEach(link => {
        const id = link.getAttribute("href")?.replace(/^#/, "");
        if (id && figMap[id] !== undefined) {
            link.textContent = figMap[id];
        }
    });

    document.querySelectorAll("a.figref-full").forEach(link => {
        const id = link.getAttribute("href")?.replace(/^#/, "");
        if (id && figMap[id] !== undefined) {
            link.textContent = `Figure ${figMap[id]}`;
        }
    });
}

document.addEventListener("DOMContentLoaded", function () {
    createTOC();
    numberFiguresAndReferences();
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
