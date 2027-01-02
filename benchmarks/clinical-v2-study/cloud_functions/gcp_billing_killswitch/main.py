import base64
import json
import logging
import os

import functions_framework
from googleapiclient import discovery

PROJECT_ID = os.environ["GCP_PROJECT"]
PROJECT_NAME = f"projects/{PROJECT_ID}"
HARD_CAP_USD = float(os.environ.get("HARD_CAP_USD", "270.0"))


def _delete_all_vms_fallback():
    compute = discovery.build("compute", "v1", cache_discovery=False)
    req = compute.instances().aggregatedList(project=PROJECT_ID)
    deleted = []
    while req is not None:
        resp = req.execute()
        for zone_key, scoped in (resp.get("items") or {}).items():
            zone = zone_key.split("/")[-1]
            for inst in scoped.get("instances") or []:
                status = inst.get("status", "")
                name = inst.get("name", "")
                if name and status not in ("TERMINATED", "STOPPING"):
                    logging.critical("FALLBACK_DELETE_VM zone=%s name=%s status=%s", zone, name, status)
                    compute.instances().delete(project=PROJECT_ID, zone=zone, instance=name).execute()
                    deleted.append(f"{zone}/{name}")
        req = compute.instances().aggregatedList_next(previous_request=req, previous_response=resp)
    return deleted


@functions_framework.cloud_event
def stop_billing(cloud_event):
    """Unlink Cloud Billing on GCP_PROJECT if gross cost >= HARD_CAP_USD."""
    data = cloud_event.data or {}
    message = data.get("message", {}) if isinstance(data, dict) else {}
    raw_b64 = message.get("data", "")
    if not raw_b64:
        logging.warning("EMPTY_PUBSUB_MESSAGE %s", data)
        return

    payload = json.loads(base64.b64decode(raw_b64).decode("utf-8"))
    cost_amount = float(payload.get("costAmount", 0.0))
    budget_amount = float(payload.get("budgetAmount", 0.0))
    threshold = payload.get("alertThresholdExceeded")
    display_name = payload.get("budgetDisplayName", "")

    logging.info(
        "BUDGET_EVENT display=%s cost=%.4f budget=%.4f threshold=%s hard_cap=%.2f",
        display_name,
        cost_amount,
        budget_amount,
        threshold,
        HARD_CAP_USD,
    )

    billing = discovery.build("cloudbilling", "v1", cache_discovery=False)
    info = billing.projects().getBillingInfo(name=PROJECT_NAME).execute()
    billing_enabled = bool(info.get("billingEnabled"))

    if cost_amount < HARD_CAP_USD:
        logging.info(
            "SAFE_BELOW_CAP billingEnabled=%s cost=%.4f < %.2f; billing untouched",
            billing_enabled,
            cost_amount,
            HARD_CAP_USD,
        )
        return

    if not billing_enabled:
        logging.info("BILLING_ALREADY_DISABLED project=%s", PROJECT_NAME)
        return

    logging.critical(
        "HARD_CAP_TRIGGERED cost=%.4f >= %.2f; disabling billing on %s",
        cost_amount,
        HARD_CAP_USD,
        PROJECT_NAME,
    )
    try:
        res = (
            billing.projects()
            .updateBillingInfo(name=PROJECT_NAME, body={"billingAccountName": ""})
            .execute()
        )
        logging.critical("BILLING_DISABLED_RESULT %s", json.dumps(res))
    except Exception as exc:
        logging.critical("BILLING_DISABLE_ERROR %s; running compute fallback", exc)
        deleted = _delete_all_vms_fallback()
        logging.critical("FALLBACK_DELETED_VMS %s", json.dumps(deleted))
        raise
