document.addEventListener("DOMContentLoaded", () => {
    // Sphinx Book Theme and PyData Sphinx Theme bind the first toggle, which
    // the book theme hides. Forward clicks from the visible article button.
    const button = document.querySelector(".bd-header-article button.primary-toggle");
    const themeButton = document.querySelector("#pst-header button.primary-toggle");
    const sidebar = document.getElementById("pst-primary-sidebar");
    const dialog = document.getElementById("pst-primary-sidebar-modal");
    if (!button || !themeButton || !sidebar || !dialog) {
        return;
    }

    const desktop = window.matchMedia("(min-width: 992px)");
    const updateButton = () => {
        const expanded = desktop.matches
            ? !sidebar.classList.contains("pst-sidebar-hidden")
            : dialog.open;
        button.setAttribute("aria-controls", desktop.matches ? sidebar.id : dialog.id);
        button.setAttribute("aria-expanded", String(expanded));
    };

    button.addEventListener("click", () => {
        // The mobile dialog restores focus to the element focused when it opens.
        button.focus();
        themeButton.click();
        updateButton();
    });
    dialog.addEventListener("close", updateButton);
    desktop.addEventListener("change", () => {
        if (desktop.matches && dialog.open) {
            dialog.close();
        }
        updateButton();
    });
    updateButton();
});
