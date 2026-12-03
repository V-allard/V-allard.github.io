/* Galerie : clic sur une figure pour l'agrandir.
   Navigation : flèches gauche/droite, Échap pour fermer, clic sur le fond pour fermer.
   Sans JavaScript, chaque image reste un simple lien vers le fichier. */
(function () {
  var links = Array.prototype.slice.call(document.querySelectorAll('a.zoom'));
  if (!links.length || typeof HTMLDialogElement === 'undefined') return;

  var dlg = document.createElement('dialog');
  dlg.className = 'lightbox';
  dlg.setAttribute('aria-label', 'Enlarged illustration');
  dlg.innerHTML =
    '<button class="lb-close" type="button" aria-label="Close">&times;</button>' +
    '<button class="lb-prev" type="button" aria-label="Previous illustration">&#8249;</button>' +
    '<figure class="lb-figure"><img class="lb-img" alt=""><figcaption class="lb-caption"></figcaption></figure>' +
    '<button class="lb-next" type="button" aria-label="Next illustration">&#8250;</button>' +
    '<p class="lb-count" aria-live="polite"></p>';
  document.body.appendChild(dlg);

  var img = dlg.querySelector('.lb-img');
  var cap = dlg.querySelector('.lb-caption');
  var count = dlg.querySelector('.lb-count');
  var current = 0;

  function show(i) {
    current = (i + links.length) % links.length;
    var a = links[current];
    var thumb = a.querySelector('img');
    img.src = a.getAttribute('href');
    img.alt = thumb ? thumb.alt : '';
    var fc = a.closest('figure') && a.closest('figure').querySelector('figcaption');
    cap.innerHTML = fc ? fc.innerHTML : '';
    count.textContent = (current + 1) + ' / ' + links.length;
  }

  links.forEach(function (a, i) {
    a.addEventListener('click', function (e) {
      if (e.metaKey || e.ctrlKey || e.shiftKey) return; // laisser ouvrir dans un nouvel onglet
      e.preventDefault();
      show(i);
      dlg.showModal();
    });
  });

  dlg.querySelector('.lb-close').addEventListener('click', function () { dlg.close(); });
  dlg.querySelector('.lb-prev').addEventListener('click', function () { show(current - 1); });
  dlg.querySelector('.lb-next').addEventListener('click', function () { show(current + 1); });
  dlg.addEventListener('keydown', function (e) {
    if (e.key === 'ArrowLeft') { e.preventDefault(); show(current - 1); }
    if (e.key === 'ArrowRight') { e.preventDefault(); show(current + 1); }
  });
  // clic en dehors de l'image et de la légende : fermer
  dlg.addEventListener('click', function (e) { if (e.target === dlg) dlg.close(); });
  // rendre le focus à la vignette d'origine
  dlg.addEventListener('close', function () { links[current].focus(); });
})();
