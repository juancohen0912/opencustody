# Privacy

opencustody is a library and command-line tool that runs entirely on your own computer.

- It **collects no data**: no telemetry, analytics, crash reports or usage statistics.
- It **makes no network requests**.
- It **stores nothing** except the files you explicitly ask it to write (for example an HTML report).
- Generated reports contain only the values you supplied plus calculated results and a timestamp; they load no external fonts, scripts or images, so opening one does not reveal anything to a third party.
- It uses **no cookies** and has no web component. If a hosted web calculator is added in the future, it will ship with its own privacy and cookie policy before launch.

Measurement data can be commercially sensitive. Treat your configuration files and reports as you would any custody-transfer record, and avoid committing real operational data to public repositories. The examples in this repository are synthetic.
