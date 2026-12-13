// =====================================================================
//  Modèle « polytechnique » (TypographiX) transposé en Typst
//  Reproduit la mise en page de polytechnique.sty avec les options
//  a4paper, fancysections, titlepage, et \geometry{hmargin=2.5cm}.
//
//  Utilisation (voir main.typ) :
//    #import "template.typ": *
//    #show: rapport.with(titre: "...", sous-titre: "...", auteurs: (...))
//
//  Polices : le dossier fonts/ contient Latin Modern (comme LaTeX).
//    - typst.app : déposer le dossier fonts/ dans le projet, rien d'autre à faire.
//    - en local  : typst compile --font-path fonts main.typ
// =====================================================================

// ---------- Couleurs de la charte (polytechnique.sty) ----------
#let bleu303 = rgb(0, 62, 92)
#let bleu303pale = rgb(204, 216, 222) // bleu303 à 20 % sur blanc
#let rouge485 = rgb(213, 43, 30)
#let bleu315 = rgb(0, 104, 128)

// ---------- Polices ----------
#let police-texte = ("Latin Modern Roman", "New Computer Modern")
#let police-sans = ("Latin Modern Sans",)
#let police-petites-caps = ("Latin Modern Roman Caps", "New Computer Modern")
#let police-maths = ("Latin Modern Math", "New Computer Modern Math")

// ---------- Tailles LaTeX (classe article, 11pt) ----------
#let normalsize = 10.9pt
#let large = 12pt
#let Large = 14.4pt
#let LARGE = 17.28pt
#let Huge = 24.88pt

// ---------- Date en français (comme \today avec babel) ----------
#let date-fr(d) = {
  let mois = ("janvier", "février", "mars", "avril", "mai", "juin", "juillet",
    "août", "septembre", "octobre", "novembre", "décembre")
  let jour = if d.day() == 1 [1#super[er]] else [#d.day()]
  [#jour #mois.at(d.month() - 1) #d.year()]
}

// ---------- Page de titre (\titlepagelayout) ----------
#let page-de-titre(titre, sous-titre, auteurs, date) = page(header: none, footer: none, {
  set par(first-line-indent: 0pt, justify: false, spacing: 0pt)
  set block(spacing: 0pt)
  set align(center)

  // Armoiries pâles en fond, en haut de la zone de texte (hauteur 0,6 \textheight)
  place(top + center, image("assets/armes-pale.svg", height: 133.2mm))

  v(43.8mm)
  block(par(leading: 12.7pt, text(font: police-sans, size: Huge, weight: "bold",
    fill: bleu303, upper(titre))))

  v(47.7mm)
  if sous-titre != none {
    block(par(leading: 8.7pt, text(font: police-sans, size: LARGE, weight: "bold",
      fill: bleu303, sous-titre)))
  }

  v(36.1mm)
  block(text(font: police-sans, size: Large, fill: bleu303, date))

  v(5.8mm)
  block(image("assets/filet-court-bleu303.svg", width: 9.4mm))

  v(5.4mm)
  block(par(leading: 7.9pt, text(font: police-texte, size: Large, fill: bleu303, auteurs)))

  // Logo vertical en bas de page (déborde de moitié dans la marge du bas)
  place(bottom + center, dy: 14.2mm, image("assets/logovert.svg", height: 40.8mm))
})

// ---------- Table des matières (\tableofcontents de la classe article) ----------
#let table-des-matieres(profondeur: 3) = {
  heading(numbering: none, outlined: false)[Table des matières]
  v(3.85mm)
  context {
    let titres = query(heading.where(outlined: true)).filter(
      t => t.numbering != none and t.level <= profondeur)
    // Annexes (titres numérotés « A.1 ») : une entrée « Annexes », puis seulement A, B, C…
    let annexes-vues = false
    for t in titres {
      let annexe = t.numbering == "A.1"
      if annexe and t.level > 1 { continue }
      let loc = t.location()
      let num = numbering(t.numbering, ..counter(heading).at(loc))
      let pg = counter(page).at(loc).first()
      if annexe and not annexes-vues {
        annexes-vues = true
        block(above: 17pt, below: 0pt, link(loc, strong(grid(
          columns: (1.5em, 1fr, auto),
          [], [Annexes], str(pg),
        ))))
      }
      let niveau = if annexe { 2 } else { t.level }
      let ligne = if niveau == 1 {
        strong(grid(
          columns: (1.5em, 1fr, auto),
          num, t.body, str(pg),
        ))
      } else {
        let retrait = if niveau == 2 { 1.5em } else { 3.8em }
        let largeur = if niveau == 2 { 2.3em } else { 3.2em }
        grid(
          columns: (retrait, largeur, 1fr, 1.55em),
          [], num,
          [#t.body #box(width: 1fr, repeat[#h(0.25em).#h(0.25em)])],
          align(right, str(pg)),
        )
      }
      block(above: if niveau == 1 { 17pt } else { 6pt }, below: 0pt, link(loc, ligne))
    }
  }
}

// ---------- Théorèmes (amsthm, numérotés par section : 1.1, 1.2...) ----------
#let _environnement(nom, titre, corps, italique: true) = {
  counter("thm").step()
  block(above: 15pt, below: 15pt, width: 100%, {
    set par(first-line-indent: 0pt)
    context {
      let s = counter(heading).get().first()
      let n = counter("thm").get().first()
      strong(nom + " " + str(s) + "." + str(n))
    }
    if titre != none [ (#titre)]
    strong[.]
    h(5pt)
    if italique { emph(corps) } else { corps }
  })
}

// Style « plain » (corps en italique), comme \newtheorem dans le .tex d'origine
#let theoreme(titre: none, corps) = _environnement("Théorème", titre, corps)
#let proposition(titre: none, corps) = _environnement("Proposition", titre, corps)
#let lemme(titre: none, corps) = _environnement("Lemme", titre, corps)
#let corollaire(titre: none, corps) = _environnement("Corollaire", titre, corps)
#let conjecture(titre: none, corps) = _environnement("Conjecture", titre, corps)
#let definition(titre: none, corps) = _environnement("Définition", titre, corps)
// Style « definition » (corps droit)
#let rappel(titre: none, corps) = _environnement("Rappel", titre, corps, italique: false)

// Démonstration (environnement proof d'amsthm, avec le carré final)
#let preuve(corps) = block(above: 15pt, below: 15pt, width: 100%, {
  set par(first-line-indent: 0pt)
  emph[Démonstration.]
  h(5pt)
  corps
  h(1fr)
  box(rect(width: 6.5pt, height: 6.5pt, stroke: 0.4pt))
})

// ---------- Le modèle complet ----------
#let rapport(
  titre: "titre",
  sous-titre: none,
  auteurs: (),
  date: auto,
  titre-court: none,   // titre affiché dans l'en-tête (par défaut : le titre)
  sommaire: true,      // table des matières après la page de titre
  corps,
) = {
  let auteurs-texte = if type(auteurs) == array { auteurs.join(", ") } else { auteurs }
  let date-texte = if date == auto { date-fr(datetime.today()) }
    else if type(date) == datetime { date-fr(date) } else { date }
  let court = if titre-court == none { titre } else { titre-court }

  set document(title: if type(titre) == str { titre } else { none })

  // Géométrie : top 40 mm, bottom 35 mm, marges latérales 2,5 cm
  set page(
    paper: "a4",
    margin: (left: 25mm, right: 25mm, top: 40mm, bottom: 30mm),
    header-ascent: 12mm,
    footer-descent: 13.75mm,
    // En-tête : titre court en petites capitales à gauche, logo horizontal à droite
    header: grid(
      columns: (1fr, auto),
      align: (left + horizon, right + horizon),
      h(2.7mm) + text(font: police-petites-caps, size: normalsize, fill: bleu303, court),
      image("assets/logohori.svg", height: 20mm),
    ),
    // Pied de page : petit filet bleu et numéro de page
    footer: stack(
      dir: ttb,
      spacing: 0.75mm,
      align(center, line(length: 4mm, stroke: 0.3mm + bleu303)),
      align(center, text(font: police-texte, size: normalsize, fill: bleu303,
        context counter(page).display())),
    ),
  )

  // Texte courant
  set text(font: police-texte, size: normalsize, lang: "fr")
  // Mise en page aérée : interligne plus grand et vrai espace entre paragraphes
  set par(justify: true, leading: 0.78em, spacing: 1.25em, first-line-indent: 0pt)
  show math.equation: set text(font: police-maths)
  set math.equation(numbering: "(1)")
  // équations centrées : de l'air au-dessus et au-dessous
  show math.equation.where(block: true): set block(above: 1.3em, below: 1.3em)
  // listes : retrait et espace entre les points
  set list(marker: [—], indent: 0.8em, body-indent: 0.6em, spacing: 0.9em)
  set enum(indent: 0.8em, body-indent: 0.6em, spacing: 0.9em)
  show list: set block(above: 1.1em, below: 1.1em)
  show enum: set block(above: 1.1em, below: 1.1em)
  // figures et tableaux : bien détachés du texte
  set figure(gap: 12pt)
  show figure: set block(above: 2em, below: 2em)
  show figure.caption: set par(leading: 0.65em)
  set figure.caption(separator: [ -- ])
  show figure.where(kind: table): set figure.caption(position: bottom)
  show link: set text(fill: black)  // hyperref [hidelinks]

  // Titres (option fancysections)
  set heading(numbering: "1.1")

  // \section : centré, rouge, sans-serif gras, numéro au-dessus, MAJUSCULES, filet long rouge
  show heading.where(level: 1): it => {
    counter("thm").update(0)
    block(width: 100%, above: 14mm, below: 9mm, {
      set align(center)
      set par(first-line-indent: 0pt, justify: false, leading: 10.5pt)
      block(below: 0pt, text(font: police-sans, size: LARGE, weight: "bold", fill: rouge485, {
        if it.numbering != none {
          context counter(heading).display(it.numbering)
          linebreak()
        }
        upper(it.body)
      }))
      block(above: 3.0mm, below: 0pt, image("assets/filet-long-rouge.svg", width: 43.7mm))
    })
  }

  // \subsection : petites capitales, bleu 315, filet court en dessous
  show heading.where(level: 2): it => block(width: 100%, above: 12mm, below: 6.5mm, {
    set par(first-line-indent: 0pt, justify: false)
    block(below: 0pt, text(font: police-petites-caps, size: Large, weight: "regular", fill: bleu315, {
      if it.numbering != none {
        context counter(heading).display(it.numbering)
        h(0.5em)
      }
      it.body
    }))
    block(above: 3.6mm, below: 0pt, image("assets/filet-court-bleu315.svg", width: 9.8mm))
  })

  // \subsubsection : petites capitales, bleu 303, puce avant le titre
  show heading.where(level: 3): it => block(width: 100%, above: 9.5mm, below: 5.5mm, {
    set par(first-line-indent: 0pt, justify: false)
    text(font: police-petites-caps, size: large, weight: "regular", fill: bleu303, {
      if it.numbering != none {
        context counter(heading).display(it.numbering)
        h(0.5em)
      }
      [• ]
      it.body
    })
  })

  page-de-titre(titre, sous-titre, auteurs-texte, date-texte)

  if sommaire {
    table-des-matieres()
    pagebreak()
  }

  corps
}
