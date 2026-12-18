<!--
Add here global page variables to use throughout your
website.
The website_* must be defined for the RSS to work
-->
@def date_format = "d U yyyy"
@def website_title = "The Hornery"
@def website_descr = "My professional website"
@def website_url   = "https://fusion809.github.io/"
@def title = "Tag"
@def author = "Brenton Horne"

@def mintoclevel = 2
@def noeval = true

<!--
Add here files or directories that should be ignored by Franklin, otherwise
these files might be copied and, if markdown, processed by Franklin which
you might not want. Indicate directories by ending the name with a `/`.
-->
@def ignore = ["node_modules/", ".CondaPkg/", ".kilo/", "franklin", "franklin.pub", "heatEquation/"]
<!--@def utils = utils.jl
<!--
Add here global latex commands to use throughout your
pages. It can be math commands but does not need to be.
For instance:
* \newcommand{\phrase}{This is a long phrase to copy.}
-->
\newcommand{\R}{\mathbb R}
\newcommand{\scal}[1]{\langle #1 \rangle}
\newcommand{\schrod}{Schrödinger}
\newcommand{\figref}[1]{~~~<a class="figref" href="#!#1"></a>~~~}
\newcommand{\Figref}[1]{~~~<a class="figref-full" href="#!#1"></a>~~~}
\newcommand{\figure}[5]{~~~<figure id="!#1" style="float: !#2;"><img src="!#4" width="!#3" loading="lazy" decoding="async"/><figcaption>~~~!#5~~~</figcaption></figure>~~~}
\newcommand{\coderef}[1]{~~~<span class="code-listing-ref" data-label="!#1"><a class="code-listing-number" href="#"></a></span>~~~}
