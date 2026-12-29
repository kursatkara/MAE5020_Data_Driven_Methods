# MAE 5020 Data-Driven Methods in Aerospace Engineering

Kursat Kara, Oklahoma State University

**Live site: https://kursatkara.github.io/MAE5020_Data_Driven_Methods/**

The website of the graduate course: a 15-week schedule, and for each topic notes and slides that can be written on, a playground, practice problems
with hints and worked solutions, and a Python notebook. The course goes from linear algebra and classic methods to neural networks, transformers and
neural operators, and applies them to problems from across aerospace engineering.

The engine and 16 of the sections come from [Open Aerodynamics](https://github.com/kursatkara/open-aerodynamics). This repository has its own full copy,
so a correction to a shared section has to be made in both.

## Build

```
npm install          # once
npm run build        # pages and PDFs into docs/ (needs Chromium for the PDFs)
npm run check        # numbers, pages, pen and PDFs
node tools/serve.js  # look at the site on this computer
```

`src/schedule.json` holds the weeks of the term, `src/site.json` the topics. How the parts fit together and how to add a section: [AGENTS.md](AGENTS.md).

## License

Text and figures: [CC BY 4.0](LICENSE-CONTENT.md). Code: [MIT](LICENSE). Parts by others: [THIRD-PARTY.md](THIRD-PARTY.md).
