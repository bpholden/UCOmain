#!/usr/bin/env  /opt/kroot/bin/kpython
"""
EmailObserved.py observed_targets [program_emails] [--dry-run]

Summarize the targets in an observed_targets file by program (the owner= field)
and email each program's list to the addresses given for it in program_emails.
A program with no addresses in program_emails gets no email.

Main.sin calls send_observed() at the end of the night, before observed_targets
is rotated by logpush.

program_emails has one program per line: the program ID followed by one or more
email addresses, separated by spaces or commas. Text after # is ignored.

    2026B_A001   pi@example.edu, student@example.edu
    public       holden@ucolick.org
"""
import argparse
import datetime
import os
import smtplib
from email.mime.text import MIMEText

import ObservedLog
try:
    from apflog import apflog
except:
    from fake_apflog import apflog

FROM_ADDR = "APF <holden@ucolick.org>"
DEFAULT_EMAILS = "/usr/local/lick/data/apf/main/program_emails"


def read_emails(fn):
    """Return a dict of program ID -> list of email addresses."""
    emails = {}
    with open(fn) as f:
        for line in f:
            fields = line.split('#')[0].replace(',', ' ').split()
            if len(fields) > 1:
                emails[fields[0]] = fields[1:]
    return emails


def summarize(obslog):
    """Return a dict of program ID -> list of (name, time, template flag)."""
    by_program = {}
    for name, t, temp, owner in zip(obslog.names, obslog.times, obslog.temps, obslog.owners):
        by_program.setdefault(owner, []).append((name, t, temp))
    return by_program


def format_time(t):
    """Times are (hour, minute) from uth/utm, or a UNIX timestamp."""
    if isinstance(t, tuple):
        return "%02d:%02d UT" % t
    return datetime.datetime.fromtimestamp(t, datetime.timezone.utc).strftime("%H:%M UT")


def format_body(program, observations, night):
    lines = ["Targets observed with the APF for program %s on the night of %s:" % (program, night), ""]
    for name, t, temp in observations:
        flag = "  (template)" if temp == "Y" else ""
        lines.append("  %-20s %s%s" % (name, format_time(t), flag))
    lines += ["", "Total observations: %d" % len(observations)]
    return "\n".join(lines) + "\n"


def send_observed(observed_fn, emails_fn=DEFAULT_EMAILS, dry_run=False):
    """Email each program in observed_fn its observed targets.
    Returns the number of emails sent (or, with dry_run, built)."""
    if not os.path.exists(emails_fn):
        apflog("No program email file %s, not sending observed target emails" % (emails_fn),
               level='warn', echo=True)
        return 0

    obslog = ObservedLog.ObservedLog(observed_fn)
    emails = read_emails(emails_fn)

    # The file is last written at the end of the night, so step back
    # 12 hours to get the local date the night started on.
    mtime = datetime.datetime.fromtimestamp(os.path.getmtime(observed_fn))
    night = (mtime - datetime.timedelta(hours=12)).strftime("%Y-%m-%d")

    messages = []
    for program, observations in summarize(obslog).items():
        if not emails.get(program):
            apflog("No email address for program %s, skipping %d observations" %
                   (program, len(observations)), echo=True)
            continue
        msg = MIMEText(format_body(program, observations, night))
        msg["Subject"] = "[APF] Observed targets for %s, night of %s" % (program, night)
        msg["From"] = FROM_ADDR
        msg["To"] = ", ".join(emails[program])
        messages.append(msg)

    if dry_run:
        for msg in messages:
            apflog("Would send:\n%s" % (msg.as_string()), echo=True)
        return len(messages)

    if messages:
        s = smtplib.SMTP('localhost')
        for msg in messages:
            s.send_message(msg)
            apflog("Sent %s to %s" % (msg["Subject"], msg["To"]), echo=True)
        s.quit()
    return len(messages)


def main():
    parser = argparse.ArgumentParser(description="Email each program the targets observed for it.")
    parser.add_argument("observed", help="observed_targets file")
    parser.add_argument("emails", nargs="?", default=DEFAULT_EMAILS,
                        help="file of program ID and email addresses (default %s)" % DEFAULT_EMAILS)
    parser.add_argument("--dry-run", action="store_true", help="print the emails instead of sending them")
    args = parser.parse_args()
    send_observed(args.observed, args.emails, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
